"""Cross-check fields.h kernels against Python big-int reference implementations (random inputs)."""
import ctypes, random, subprocess, os
here=os.path.dirname(os.path.abspath(__file__))
src=r'''
#include "fields.h"
uint64_t t_f64(uint64_t a,uint64_t b){return f64_mul(a,b);}
void t_f127(const uint64_t*a,const uint64_t*b,uint64_t*o){f127 x={{a[0],a[1]}},y={{b[0],b[1]}};f127 r=f127_mul(x,y);o[0]=r.w[0];o[1]=r.w[1];}
uint64_t t_p64(uint64_t a,uint64_t b){return p64_mul(a,b);}
uint64_t t_g(uint64_t a,uint64_t b){return g_mul(a,b);}
void t_p127(const uint64_t*a,const uint64_t*b,uint64_t*o){u128 x=((u128)a[1]<<64)|a[0],y=((u128)b[1]<<64)|b[0];u128 r=p127_mul(x,y);o[0]=(uint64_t)r;o[1]=(uint64_t)(r>>64);}
'''
open(os.path.join(here,"_t.c"),"w").write(src)
subprocess.check_call(["gcc","-O2","-march=native","-shared","-fPIC","-o",os.path.join(here,"_t.so"),os.path.join(here,"_t.c")])
L=ctypes.CDLL(os.path.join(here,"_t.so"))
for f in ("t_f64","t_p64","t_g"): getattr(L,f).restype=ctypes.c_uint64; getattr(L,f).argtypes=[ctypes.c_uint64]*2
def clmul(a,b):
    r=0
    while b:
        if b&1: r^=a
        a<<=1;b>>=1
    return r
def pmod(a,m):
    d=m.bit_length()
    while a.bit_length()>=d: a^=m<<(a.bit_length()-d)
    return a
M64=(1<<64)|0b11011; M127=(1<<127)|3
PP64=2**64-13493; PG=2**64-2**32+1; PP127=2**127-754845
def arr(x): return (ctypes.c_uint64*2)(x&(2**64-1),x>>64)
rng=random.Random(1); N=20000
for i in range(N):
    a,b=rng.getrandbits(64),rng.getrandbits(64)
    assert L.t_f64(a,b)==pmod(clmul(a,b),M64)
    assert L.t_p64(a%PP64,b%PP64)==(a%PP64)*(b%PP64)%PP64
    assert L.t_g(a%PG,b%PG)==(a%PG)*(b%PG)%PG
    A,B=rng.getrandbits(127),rng.getrandbits(127); o=(ctypes.c_uint64*2)()
    if i%7==0: A,B=(1<<127)-1-rng.getrandbits(4),(1<<127)-1-rng.getrandbits(3)   # stress top bits
    L.t_f127(arr(A),arr(B),o); assert o[0]|(o[1]<<64)==pmod(clmul(A,B),M127)
    A%=PP127;B%=PP127
    if i%5==0: A,B=PP127-1-rng.getrandbits(3),PP127-1-rng.getrandbits(5)
    L.t_p127(arr(A),arr(B),o); assert o[0]|(o[1]<<64)==A*B%PP127,(A,B)
print(f"fields.h: {N} random cross-checks each for GF(2^64), GF(2^127), F_(2^64-13493), Goldilocks, F_(2^127-754845): OK")
