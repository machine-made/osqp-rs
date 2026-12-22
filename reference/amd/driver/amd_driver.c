/* SPDX-License-Identifier: Apache-2.0 */
/* Zeroed scratch makes every written work array reproducible. */
#include "amd_internal.h"
#include <stdint.h>
#include <inttypes.h>
#include <string.h>

_Static_assert(sizeof(Int) == 8, "Use 64-bit AMD indices");
_Static_assert(sizeof(OSQPFloat) == 8, "Use double precision");

static FILE *out;
static Int *ints(size_t n) { return calloc(n ? n : 1, sizeof(Int)); }
static void ivec(const char *name, const Int *v, size_t n) {
    fprintf(out, "\"%s\":[", name);
    for (size_t k=0; k<n; k++) fprintf(out, "%s%lld", k ? "," : "", (long long)v[k]);
    fprintf(out, "]");
}
static void fvec(const char *name, const OSQPFloat *v, size_t n) {
    fprintf(out, "\"%s\":[", name);
    for (size_t k=0; k<n; k++) {
        uint64_t bits; memcpy(&bits, &v[k], sizeof(bits));
        fprintf(out, "%s\"%016" PRIx64 "\"", k ? "," : "", bits);
    }
    fprintf(out, "]");
}
static void state(const Int *pe, const Int *iw, const Int *len, size_t n,
                  size_t iwlen, const Int *nv, const Int *next, const Int *last,
                  const Int *head, const Int *elen, const Int *degree, const Int *w,
                  const OSQPFloat *info) {
    ivec("pe",pe,n);fprintf(out,",");ivec("iw",iw,iwlen);fprintf(out,",");
    ivec("len",len,n);fprintf(out,",");ivec("nv",nv,n);fprintf(out,",");
    ivec("next",next,n);fprintf(out,",");ivec("last",last,n);fprintf(out,",");
    ivec("head",head,n);fprintf(out,",");ivec("elen",elen,n);fprintf(out,",");
    ivec("degree",degree,n);fprintf(out,",");ivec("w",w,n);fprintf(out,",");
    fvec("info",info,AMD_INFO);
}
int main(int argc, char **argv) {
    if (argc != 3) return 2;
    FILE *in=fopen(argv[1],"r");
    if (!in) return 2;
    Int n, nz, use_control;
    OSQPFloat control[AMD_CONTROL]={0}, defaults[AMD_CONTROL], info[AMD_INFO];
    if (fscanf(in,"%lld %lld %lld %lf %lf",&n,&nz,&use_control,&control[0],&control[1])!=5 || nz<0) return 2;
    size_t nn=n<0 ? 0 : (size_t)n;
    Int *ap=ints(nn+1), *ai=ints((size_t)nz), *p=ints(nn);
    Int *parent=ints(nn), *npiv=ints(nn), *fsize=ints(nn);
    for(size_t j=0;j<=nn;j++) if(fscanf(in,"%lld",&ap[j])!=1) return 2;
    for(Int j=0;j<nz;j++) if(fscanf(in,"%lld",&ai[j])!=1) return 2;
    for(size_t j=0;j<nn;j++) if(fscanf(in,"%lld",&parent[j])!=1) return 2;
    for(size_t j=0;j<nn;j++) if(fscanf(in,"%lld",&npiv[j])!=1) return 2;
    for(size_t j=0;j<nn;j++) if(fscanf(in,"%lld",&fsize[j])!=1) return 2;
    if(fclose(in)) return 2;
    out=fopen(argv[2],"w");if(!out) return 2;
    OSQPFloat *ctl=use_control ? control : NULL;
    Int valid=AMD_valid(n,n,ap,ai);
    Int status=AMD_order(n,ap,ai,p,ctl,info);
    fprintf(out,"{\"valid\":%lld,\"order\":{\"status\":%lld,",valid,status);
    ivec("p",p,nn);fprintf(out,",");fvec("info",info,AMD_INFO);fprintf(out,"},");
    AMD_defaults(defaults);fvec("defaults",defaults,AMD_CONTROL);
    if(valid!=AMD_INVALID) {
        Int *rp=ints(nn+1), *ri=ints((size_t)nz), *w=ints(nn), *flag=ints(nn);
        AMD_preprocess(n,ap,ai,rp,ri,w,flag);
        fprintf(out,",\"preprocess\":{");ivec("rp",rp,nn+1);fprintf(out,",");
        ivec("ri",ri,(size_t)nz);fprintf(out,",");ivec("w",w,nn);fprintf(out,",");ivec("flag",flag,nn);fprintf(out,"}");
        const Int *cp=valid==AMD_OK_BUT_JUMBLED ? rp : ap;
        const Int *ci=valid==AMD_OK_BUT_JUMBLED ? ri : ai;
        Int *len=ints(nn), *tp=ints(nn);
        size_t nzaat=AMD_aat(n,cp,ci,len,tp,info);
        fprintf(out,",\"aat\":{\"nzaat\":%zu,",nzaat);ivec("len",len,nn);fprintf(out,",");ivec("tp",tp,nn);fprintf(out,",");fvec("info",info,AMD_INFO);fprintf(out,"}");
        if(n>0) {
            size_t slen=nzaat+nzaat/5+7*nn, iwlen=slen-6*nn;
            Int *s=ints(slen), *pinv=ints(nn);
            AMD_1(n,cp,ci,p,pinv,len,(Int)slen,s,ctl,info);
            fprintf(out,",\"one\":{");ivec("p",p,nn);fprintf(out,",");ivec("pinv",pinv,nn);fprintf(out,",");ivec("len",len,nn);fprintf(out,",");ivec("s",s,slen);fprintf(out,",");fvec("info",info,AMD_INFO);fprintf(out,"}");
            /* A separate symmetric row form exercises AMD_2 directly. */
            Int *pe=ints(nn), *iw=ints(iwlen), *nv=ints(nn), *next=ints(nn), *last=ints(nn), *head=ints(nn), *elen=ints(nn), *degree=ints(nn);
            unsigned char *pattern=calloc(nn*nn,1);
            for(size_t j=0;j<nn;j++) for(Int q=cp[j];q<cp[j+1];q++) if(ci[q]!=(Int)j) {pattern[j*nn+(size_t)ci[q]]=1;pattern[(size_t)ci[q]*nn+j]=1;}
            size_t pfree=0;
            for(size_t j=0;j<nn;j++) {pe[j]=(Int)pfree;len[j]=0;for(size_t i=0;i<nn;i++) if(pattern[j*nn+i]) {iw[pfree++]=(Int)i;len[j]++;}}
            AMD_aat(n,cp,ci,len,tp,info);
            AMD_2(n,pe,iw,len,(Int)iwlen,(Int)pfree,nv,next,last,head,elen,degree,w,ctl,info);
            fprintf(out,",\"two\":{");state(pe,iw,len,nn,iwlen,nv,next,last,head,elen,degree,w,info);fprintf(out,"}");
            free(s);free(pinv);free(pe);free(iw);free(nv);free(next);free(last);free(head);free(elen);free(degree);free(pattern);
        }
        free(rp);free(ri);free(w);free(flag);free(len);free(tp);
    }
    Int *order=ints(nn), *child=ints(nn), *sibling=ints(nn), *stack=ints(nn);
    AMD_postorder(n,parent,npiv,fsize,order,child,sibling,stack);
    fprintf(out,",\"postorder\":{");ivec("order",order,nn);fprintf(out,",");ivec("child",child,nn);fprintf(out,",");ivec("sibling",sibling,nn);fprintf(out,",");ivec("stack",stack,nn);fprintf(out,"}");
    for(size_t j=0;j<nn;j++) {child[j]=EMPTY;sibling[j]=EMPTY;order[j]=EMPTY;stack[j]=0;}
    for(size_t j=nn;j>0;j--) {size_t i=j-1;if(parent[i]!=EMPTY) {sibling[i]=child[parent[i]];child[parent[i]]=(Int)i;}}
    Int k=0;for(size_t i=0;i<nn;i++) if(parent[i]==EMPTY) k=AMD_post_tree((Int)i,k,child,sibling,order,stack);
    fprintf(out,",\"post_tree\":{\"k\":%lld,",k);ivec("order",order,nn);fprintf(out,",");ivec("child",child,nn);fprintf(out,",");ivec("stack",stack,nn);fprintf(out,"}}\n");
    free(ap);free(ai);free(p);free(parent);free(npiv);free(fsize);free(order);free(child);free(sibling);free(stack);
    return fclose(out)!=0;
}
