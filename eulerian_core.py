"""Parity completion and canonical-root acceptance; nauty 2.8.9, 64-bit ABI."""
import ctypes as C
import os,sys,struct
from pathlib import Path

def library_path():
    if os.environ.get('QLC_NAUTY_LIBRARY'):
        return Path(os.environ['QLC_NAUTY_LIBRARY']).expanduser().resolve()
    name='libnautyL1-2.8.9.dylib' if sys.platform=='darwin' else 'libnautyL1-2.8.9.so'
    return Path(__file__).with_name(name)

class Options(C.Structure):
    _fields_ = [(x,C.c_int) for x in ('getcanon','digraph','writeautoms','writemarkers','defaultptn','cartesian','linelength')] + [(x,C.c_void_p) for x in ('outfile','userrefproc','userautomproc','userlevelproc','usernodeproc','usercanonproc','invarproc')] + [(x,C.c_int) for x in ('tc_level','mininvarlevel','maxinvarlevel','invararg')] + [('dispatch',C.c_void_p),('schreier',C.c_int),('extra_options',C.c_void_p)]
class Stats(C.Structure):
    _fields_=[('grpsize1',C.c_double)]+[(x,C.c_int) for x in ('grpsize2','numorbits','numgenerators','errstatus')]+[(x,C.c_ulong) for x in ('numnodes','numbadleaves')]+[('maxlevel',C.c_int)]+[(x,C.c_ulong) for x in ('tctotal','canupdates','invapplics','invsuccesses')]+[('invarsuclevel',C.c_int)]

class CanonicalRoot:
    def __init__(self,n):
        self.n=n
        if struct.calcsize('P')!=8: raise RuntimeError('Requires a 64-bit Python/nauty build')
        self.lib=C.CDLL(str(library_path()))
        self.lib.nauty_check.argtypes=[C.c_int]*4
        self.lib.nauty_check(64,1,n,28090)
        self.options=Options();o=self.options
        o.getcanon=1;o.linelength=78;o.tc_level=100;o.maxinvarlevel=1
        o.dispatch=C.addressof(C.c_char.in_dll(self.lib,'dispatch_graph'))
        self.g=(C.c_uint64*n)();self.canon=(C.c_uint64*n)()
        self.lab=(C.c_int*n)();self.ptn=(C.c_int*n)();self.orbits=(C.c_int*n)();self.stats=Stats()
        self.lib.densenauty.argtypes=[C.POINTER(C.c_uint64),C.POINTER(C.c_int),C.POINTER(C.c_int),C.POINTER(C.c_int),C.POINTER(Options),C.POINTER(Stats),C.c_int,C.c_int,C.POINTER(C.c_uint64)]
        self.lib.densenauty.restype=None
    def accepts(self,N):
        n=self.n;degrees=[x.bit_count() for x in N];mx=max(degrees)
        if degrees[-1]!=mx:return False
        first=[i for i,d in enumerate(degrees) if d==mx]
        if len(first)==1:return True
        order=first+[i for i,d in enumerate(degrees) if d!=mx]
        for i in range(n):
            self.g[i]=sum(1<<(63-j) for j in range(n) if N[i]>>j&1)
            self.lab[i]=order[i];self.ptn[i]=int(i not in (len(first)-1,n-1))
        self.lib.densenauty(self.g,self.lab,self.ptn,self.orbits,C.byref(self.options),C.byref(self.stats),1,n,self.canon)
        if self.stats.errstatus:raise RuntimeError('nauty error '+str(self.stats.errstatus))
        return self.orbits[n-1]==self.orbits[self.lab[0]]

def complete(H):
    m=len(H);odd=sum(1<<i for i,x in enumerate(H) if x.bit_count()&1)
    if not odd:return None  # new vertex would be isolated
    N=[x|(((odd>>i)&1)<<m) for i,x in enumerate(H)]+[odd]
    rootdeg=odd.bit_count()
    if any(x.bit_count()>rootdeg for x in N[:-1]):return None
    seen=0;todo=1<<m
    while todo:
        bit=todo&-todo;todo^=bit;seen|=bit;todo|=N[bit.bit_length()-1]&~seen
    return N if seen==(1<<(m+1))-1 else None

def star_dimension(N):
    n=len(N);parent=list(range(n*n));active=set()
    def find(a):
        while parent[a]!=a:parent[a]=parent[parent[a]];a=parent[a]
        return a
    for a in range(n):
        for b in range(a+1,n):
            if not N[a]>>b&1:continue
            zs=(N[a]&N[b])&~((1<<(b+1))-1)
            while zs:
                bit=zs&-zs;zs^=bit;c=bit.bit_length()-1
                ab,bc,ac=a*n+b,b*n+c,a*n+c
                active.update((ab,bc,ac));parent[find(ab)]=find(bc);parent[find(bc)]=find(ac)
    return len({find(a) for a in active})

def graph6(N):
    n=len(N);bits=[(N[j]>>i)&1 for j in range(1,n) for i in range(j)]
    bits += [0]*((-len(bits))%6)
    return chr(n+63)+''.join(chr(63+sum(bits[i+k]<<(5-k) for k in range(6))) for i in range(0,len(bits),6))
