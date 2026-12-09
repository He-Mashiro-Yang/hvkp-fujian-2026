"""Newick parsing and midpoint rooting (standard library only)."""
import re
from collections import defaultdict

class Node:
    __slots__=('name','bl','children','support')
    def __init__(self,name='',bl=0.0):
        self.name=name; self.bl=bl; self.children=[]; self.support=None

def parse(nw):
    nw=nw.strip().rstrip(';'); pos=[0]
    def node():
        n=Node()
        if nw[pos[0]]=='(':
            pos[0]+=1
            while True:
                n.children.append(node())
                if nw[pos[0]]==',': pos[0]+=1
                else: break
            pos[0]+=1
        m=re.match(r"[^,():]*",nw[pos[0]:]); lbl=m.group(0); pos[0]+=m.end()
        if n.children:
            try: n.support=float(lbl) if lbl else None
            except ValueError: n.support=None
        else:
            n.name=lbl
        if pos[0]<len(nw) and nw[pos[0]]==':':
            pos[0]+=1
            m=re.match(r"[-0-9.eE+]+",nw[pos[0]:]); n.bl=float(m.group(0)); pos[0]+=m.end()
        return n
    return node()

def _adjacency(root):
    """Undirected adjacency list: node -> [(neighbour, branch length, support on that edge)]"""
    adj=defaultdict(list)
    def rec(n):
        for c in n.children:
            sup=c.support if c.children else None
            adj[n].append((c,c.bl,sup)); adj[c].append((n,c.bl,sup))
            rec(c)
    rec(root); return adj

def _leaves(root):
    out=[]
    def rec(n):
        if not n.children: out.append(n)
        else:
            for c in n.children: rec(c)
    rec(root); return out

def _dists(start,adj):
    d={id(start):(0.0,start)}; stack=[start]
    while stack:
        u=stack.pop()
        for v,w,_ in adj[u]:
            if id(v) not in d:
                d[id(v)]=(d[id(u)][0]+w,v); stack.append(v)
    return d

def midpoint_root(root):
    adj=_adjacency(root); lv=_leaves(root)
    best=(-1,None,None)
    for a in lv:
        d=_dists(a,adj)
        for b in lv:
            if d[id(b)][0]>best[0]: best=(d[id(b)][0],a,b)
    total,a,b=best
    # path from a to b
    prev={id(a):None}; stack=[a]; nodes={id(a):a}
    while stack:
        u=stack.pop()
        for v,w,_ in adj[u]:
            if id(v) not in prev:
                prev[id(v)]=u; nodes[id(v)]=v; stack.append(v)
    path=[]; cur=b
    while cur is not None: path.append(cur); cur=prev[id(cur)]
    path=path[::-1]
    half=total/2.0; acc=0.0; na=nb=None; da=db=0.0; esup=None
    for i in range(len(path)-1):
        u,v=path[i],path[i+1]
        w,sup=next((ww,ss) for vv,ww,ss in adj[u] if vv is v)
        if acc+w>=half:
            na,nb=u,v; da=half-acc; db=w-da; esup=sup; break
        acc+=w
    def orient(node,came,bl,sup):
        nn=Node(name=node.name,bl=bl); nn.support=sup
        for v,w,s in adj[node]:
            if v is not came: nn.children.append(orient(v,node,w,s))
        return nn
    nr=Node()
    nr.children=[orient(na,nb,da,esup),orient(nb,na,db,esup)]
    return nr

def tips_in_order(root):
    out=[]
    def rec(n):
        if not n.children: out.append(n)
        else:
            for c in n.children: rec(c)
    rec(root); return out

def layout(root):
    """Return {id(node):(x,y)}; x = cumulative branch length from the root, y = leaf index"""
    tips=tips_in_order(root); pos={}
    for i,t in enumerate(tips): pos[id(t)]=[None,len(tips)-1-i]
    def setx(n,x0):
        x=x0+n.bl
        if id(n) not in pos: pos[id(n)]=[None,None]
        pos[id(n)][0]=x
        for c in n.children: setx(c,x)
    setx(root,0.0)
    def sety(n):
        if not n.children: return pos[id(n)][1]
        ys=[sety(c) for c in n.children]
        pos[id(n)][1]=sum(ys)/len(ys); return pos[id(n)][1]
    sety(root)
    return pos,tips
