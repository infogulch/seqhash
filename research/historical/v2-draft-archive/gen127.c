/* Generate seqhash127 table: BLAKE3 XOF via libblake3 if available, else we just take a CSPRNG-like expand from a seed.
   Simpler: call out to Python only for BLAKE3, do the filter in C. */
#include "fields.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static f127 gf_mul_(f127 a,f127 b){return f127_mul(a,b);}
static f127 gf_sq(f127 a){return f127_mul(a,a);}
static f127 gf_inv(f127 a){
    /* a^{2^{127}-2} = a^{-1} ; use addition chain: square-and-multiply on 127 bits of all-1s except LSB */
    f127 r={{1,0}}; f127 x=a;
    for(int i=0;i<126;i++){ r=gf_mul_(r,x); x=gf_sq(x); }   /* r = a^{2^{126}-1}, x=a^{2^{126}} */
    return r; /* a^{2^{126}-1} = a^{-1} since a^{2^{127}-1}=1 => a^{-1}=a^{2^{127}-2}=a^{(2^{126}-1)*2}= (a^{2^{126}-1})^2 ? WAIT */
    /* Correct: 2^{127}-2 = 2*(2^{126}-1). So inv = (a^{2^{126}-1})^2. */
}
/* fix inv */
static f127 gf_inv2(f127 a){
    f127 x=a; for(int i=0;i<126;i++){ /* build a^{2^{126}-1} via (((((a)^2*a)^2*a)...) */
        /* better: square-and-multiply for e=2^{127}-2 */
    }
    f127 r={{1,0}}; f127 base=a; uint64_t e_lo=0xfffffffffffffffeULL, e_hi=0x7fffffffffffffffULL; /* 2^{127}-2 */
    for(int i=0;i<64;i++){ if(e_lo&1) r=gf_mul_(r,base); base=gf_sq(base); e_lo>>=1; }
    for(int i=0;i<63;i++){ if(e_hi&1) r=gf_mul_(r,base); base=gf_sq(base); e_hi>>=1; }
    return r;
}
static int gf_tr(f127 z){ f127 s=z; uint64_t t=0; for(int i=0;i<127;i++){ t^=s.w[0]; s=gf_sq(s);} return (int)(t&1); }
static f127 det(const f127*M){ return f127_add(gf_mul_(M[0],M[3]), gf_mul_(M[1],M[2])); }
static int irr(const f127*M){
    f127 t=f127_add(M[0],M[3]); f127 n=det(M);
    if(t.w[0]==0 && t.w[1]==0) return 0;
    f127 ti=gf_inv2(t); f127 ti2=gf_mul_(ti,ti); f127 z=gf_mul_(n,ti2);
    return gf_tr(z)==1;
}
static f127 gf_sqrt(f127 a){ /* a^{2^{126}} */ for(int i=0;i<126;i++) a=gf_sq(a); return a; }
static void to_sl2(f127*M){
    f127 d=det(M); f127 s=gf_sqrt(d); f127 inv=gf_inv2(s);
    for(int i=0;i<4;i++) M[i]=gf_mul_(inv,M[i]);
}
int main(int argc,char**av){
    /* Read 256*256*64 bytes of XOF material from stdin (precomputed by Python), write accepted table to argv[1] */
    FILE*out=fopen(av[1],"wb");
    uint8_t blk[64]; int maxi=0;
    for(int b=0;b<256;b++){
        int accepted=-1; f127 M[4];
        for(int i=0;i<256;i++){
            if(fread(blk,1,64,stdin)!=64){fprintf(stderr,"short read\n");return 1;}
            for(int k=0;k<4;k++){ memcpy(&M[k].w[0],blk+16*k,8); memcpy(&M[k].w[1],blk+16*k+8,8); M[k].w[1]&=0x7fffffffffffffffULL; }
            if(irr(M)){ to_sl2(M); accepted=i; if(i>maxi)maxi=i;
                for(int k=0;k<4;k++){ fwrite(&M[k].w[0],8,1,out); fwrite(&M[k].w[1],8,1,out);} break; }
        }
        if(accepted<0){fprintf(stderr,"byte %d: no accept\n",b);return 1;}
        fprintf(stderr,"byte %3d accepted block %d\r",b,accepted);
    }
    fprintf(stderr,"\nmax block idx %d\n",maxi);
    /* also write indices: re-read? skip; Python can re-derive */
    fclose(out); return 0;
}
