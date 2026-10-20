#include "fields.h"
#include <string.h>
void hash_bytes(const f127 *table, const uint8_t *data, size_t n, f127 *out){
    f127 acc[4]={{1,0},{0,0},{0,0},{1,0}}, tmp[4];
    for(size_t i=0;i<n;i++){ m127(tmp,acc,table+4*(size_t)data[i]); memcpy(acc,tmp,sizeof acc); }
    memcpy(out,acc,sizeof acc);
}
void mat_mul_export(f127 *o, const f127 *x, const f127 *y){ m127(o,x,y); }
