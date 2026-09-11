/*
 * MPFR certificate with explicit outward allowances for the two-type
 * cardinality-constrained Max-DiCut test. It proves
 *
 *   Psi(a,b) - (64713/100000)[a/1000000 + 999999 b/1000000]
 *      <= 58213/1000000 = 0.058213
 *
 * on [0,1]^2. With the rational test parameters documented below,
 * this yields UGC hardness ratio
 * 118590464878885/143151448765848 = 0.8284265782...
 *
 * The proof uses Plackett's integral, 256-bit MPFR arithmetic with directed
 * output rounding and explicit allowances, the analytic bound |g''(r)| < 16
 * on rho in [-151/200,0], and adaptive branch-and-bound with global derivative
 * bounds.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "mpfr_min_local.h"

#define PREC 256
#define TRAP_N 4000
#define QHASH_BITS 18
#define QHASH_SIZE ((size_t)1<<QHASH_BITS)
#define MAX_STACK 2000000
#define MAX_DEPTH 40

static mpfr_t PIc, SQRT2, RHO_AA_LO, RHO_BA_LO, RHO_BB_LO, G_ALLOW;
static double QUAD_ERR_D;

static const double BETA = 58213.0/1000000.0;
static const double LIP_A = 41129.0/50000.0;
static const double LIP_B = 74371.0/50000.0;

typedef struct { uint64_t key; double q; unsigned char used; } qentry;
static qentry *qtable;

static inline uint64_t dbits(double x){ uint64_t u; memcpy(&u,&x,sizeof u); return u; }
static inline uint64_t mix64(uint64_t x){
    x ^= x >> 30; x *= UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x >> 27; x *= UINT64_C(0x94d049bb133111eb);
    x ^= x >> 31; return x;
}

static void set_frac(mpfr_t out, long num, unsigned long den, mpfr_rnd_t rnd){
    mpfr_set_si(out,num,rnd); mpfr_div_ui(out,out,den,rnd);
}

static void normal_cdf(mpfr_t out, mpfr_srcptr x){
    mpfr_t z,e;
    mpfr_init2(z,PREC); mpfr_init2(e,PREC);
    mpfr_div(z,x,SQRT2,MPFR_RNDN);
    mpfr_erf(e,z,MPFR_RNDN);
    mpfr_set_ui(out,1,MPFR_RNDN); mpfr_add(out,out,e,MPFR_RNDN); mpfr_div_ui(out,out,2,MPFR_RNDN);
    mpfr_clear(z); mpfr_clear(e);
}

static double quantile_compute(double p){
    if(p==0.5) return 0.0;
    mpfr_t lo,hi,mid,cdf,target,tmp;
    mpfr_init2(lo,PREC); mpfr_init2(hi,PREC); mpfr_init2(mid,PREC);
    mpfr_init2(cdf,PREC); mpfr_init2(target,PREC); mpfr_init2(tmp,PREC);
    mpfr_set_si(lo,-12,MPFR_RNDN); mpfr_set_si(hi,12,MPFR_RNDN); mpfr_set_d(target,p,MPFR_RNDN);
    for(int it=0;it<220;it++){
        mpfr_add(mid,lo,hi,MPFR_RNDN); mpfr_div_ui(mid,mid,2,MPFR_RNDN);
        normal_cdf(cdf,mid);
        if(mpfr_cmp(cdf,target)<0) mpfr_set(lo,mid,MPFR_RNDN);
        else mpfr_set(hi,mid,MPFR_RNDN);
    }
    mpfr_add(mid,lo,hi,MPFR_RNDN); mpfr_div_ui(mid,mid,2,MPFR_RNDN);
    double ans=mpfr_get_d(mid,MPFR_RNDN);
    /* Sanity: bracket width is far below 1e-30. */
    mpfr_sub(tmp,hi,lo,MPFR_RNDU);
    if(mpfr_get_d(tmp,MPFR_RNDU)>1e-30){
        fprintf(stderr,"quantile bracket too wide at %.17g\n",p); exit(3);
    }
    mpfr_clear(lo);mpfr_clear(hi);mpfr_clear(mid);mpfr_clear(cdf);mpfr_clear(target);mpfr_clear(tmp);
    return ans;
}

static double quantile(double p){
    uint64_t key=dbits(p); size_t idx=(size_t)(mix64(key)&(QHASH_SIZE-1));
    while(qtable[idx].used && qtable[idx].key!=key) idx=(idx+1)&(QHASH_SIZE-1);
    if(qtable[idx].used) return qtable[idx].q;
    qtable[idx].used=1; qtable[idx].key=key; qtable[idx].q=quantile_compute(p); return qtable[idx].q;
}

static void density_upper(mpfr_t out, double xd, double yd, mpfr_srcptr r){
    mpfr_t x,y,d,A,t1,t2,expo,num,den,sq;
    mpfr_init2(x,PREC);mpfr_init2(y,PREC);mpfr_init2(d,PREC);mpfr_init2(A,PREC);
    mpfr_init2(t1,PREC);mpfr_init2(t2,PREC);mpfr_init2(expo,PREC);mpfr_init2(num,PREC);
    mpfr_init2(den,PREC);mpfr_init2(sq,PREC);
    mpfr_set_d(x,xd,MPFR_RNDN); mpfr_set_d(y,yd,MPFR_RNDN);
    mpfr_sqr(t1,r,MPFR_RNDN); mpfr_set_ui(d,1,MPFR_RNDN); mpfr_sub(d,d,t1,MPFR_RNDN);
    mpfr_sqr(A,x,MPFR_RNDN); mpfr_sqr(t1,y,MPFR_RNDN); mpfr_add(A,A,t1,MPFR_RNDN);
    mpfr_mul(t1,x,y,MPFR_RNDN); mpfr_mul(t1,t1,r,MPFR_RNDN); mpfr_mul_ui(t1,t1,2,MPFR_RNDN);
    mpfr_sub(A,A,t1,MPFR_RNDN);
    mpfr_mul_ui(t2,d,2,MPFR_RNDN); mpfr_div(expo,A,t2,MPFR_RNDN); mpfr_neg(expo,expo,MPFR_RNDN);
    mpfr_exp(num,expo,MPFR_RNDU);
    mpfr_sqrt(sq,d,MPFR_RNDD); mpfr_mul(den,PIc,sq,MPFR_RNDD); mpfr_mul_ui(den,den,2,MPFR_RNDD);
    mpfr_div(out,num,den,MPFR_RNDU); mpfr_add(out,out,G_ALLOW,MPFR_RNDU);
    mpfr_clear(x);mpfr_clear(y);mpfr_clear(d);mpfr_clear(A);mpfr_clear(t1);mpfr_clear(t2);
    mpfr_clear(expo);mpfr_clear(num);mpfr_clear(den);mpfr_clear(sq);
}

/* Upper bound on D_rho(a,b)=a-Gamma_rho(a,b), rho<0. */
static void d_upper(mpfr_t out, double a, double b, mpfr_srcptr rho_lo){
    if(a<=0.0 || b>=1.0){ mpfr_set_ui(out,0,MPFR_RNDU); return; }
    if(a>=1.0){ mpfr_set_d(out,1.0-b,MPFR_RNDU); return; }
    if(b<=0.0){ mpfr_set_d(out,a,MPFR_RNDU); return; }
    double x=quantile(a), y=quantile(b);
    mpfr_t base,len,h,sum,r,g,tmp;
    mpfr_init2(base,PREC);mpfr_init2(len,PREC);mpfr_init2(h,PREC);mpfr_init2(sum,PREC);
    mpfr_init2(r,PREC);mpfr_init2(g,PREC);mpfr_init2(tmp,PREC);
    mpfr_set_d(base,a,MPFR_RNDU); mpfr_set_d(tmp,1.0-b,MPFR_RNDU); mpfr_mul(base,base,tmp,MPFR_RNDU);
    mpfr_neg(len,rho_lo,MPFR_RNDU); mpfr_div_ui(h,len,TRAP_N,MPFR_RNDU);
    mpfr_set_ui(sum,0,MPFR_RNDU);
    for(int k=0;k<=TRAP_N;k++){
        /* r_k = rho_lo * (TRAP_N-k)/TRAP_N. */
        mpfr_mul_ui(r,rho_lo,(unsigned long)(TRAP_N-k),MPFR_RNDN); mpfr_div_ui(r,r,TRAP_N,MPFR_RNDN);
        density_upper(g,x,y,r);
        if(k==0 || k==TRAP_N) mpfr_div_ui(g,g,2,MPFR_RNDU);
        mpfr_add(sum,sum,g,MPFR_RNDU);
    }
    mpfr_mul(sum,sum,h,MPFR_RNDU); mpfr_add(base,base,sum,MPFR_RNDU);
    mpfr_set_d(tmp,QUAD_ERR_D,MPFR_RNDU); mpfr_add(out,base,tmp,MPFR_RNDU);
    mpfr_clear(base);mpfr_clear(len);mpfr_clear(h);mpfr_clear(sum);mpfr_clear(r);mpfr_clear(g);mpfr_clear(tmp);
}

static double point_upper(double a,double b){
    mpfr_t daa,dba,dbb,pos,tmp,mass,neg;
    mpfr_init2(daa,PREC);mpfr_init2(dba,PREC);mpfr_init2(dbb,PREC);mpfr_init2(pos,PREC);
    mpfr_init2(tmp,PREC);mpfr_init2(mass,PREC);mpfr_init2(neg,PREC);
    d_upper(daa,a,a,RHO_AA_LO);
    d_upper(dba,b,a,RHO_BA_LO);
    d_upper(dbb,b,b,RHO_BB_LO);
    mpfr_set_ui(pos,0,MPFR_RNDU);
    set_frac(tmp,1493,10000,MPFR_RNDU); mpfr_mul(tmp,tmp,daa,MPFR_RNDU); mpfr_add(pos,pos,tmp,MPFR_RNDU);
    set_frac(tmp,6627,10000,MPFR_RNDU); mpfr_mul(tmp,tmp,dba,MPFR_RNDU); mpfr_add(pos,pos,tmp,MPFR_RNDU);
    set_frac(tmp,1880,10000,MPFR_RNDU); mpfr_mul(tmp,tmp,dbb,MPFR_RNDU); mpfr_add(pos,pos,tmp,MPFR_RNDU);
    /* Lower bound on lambda * mass, lambda=64713/100000. */
    mpfr_set_d(mass,a,MPFR_RNDD); mpfr_div_ui(mass,mass,1000000,MPFR_RNDD);
    mpfr_set_d(tmp,b,MPFR_RNDD); mpfr_mul_ui(tmp,tmp,999999,MPFR_RNDD); mpfr_div_ui(tmp,tmp,1000000,MPFR_RNDD);
    mpfr_add(mass,mass,tmp,MPFR_RNDD); set_frac(tmp,64713,100000,MPFR_RNDD); mpfr_mul(neg,tmp,mass,MPFR_RNDD);
    mpfr_sub(pos,pos,neg,MPFR_RNDU);
    double ans=mpfr_get_d(pos,MPFR_RNDU);
    mpfr_clear(daa);mpfr_clear(dba);mpfr_clear(dbb);mpfr_clear(pos);mpfr_clear(tmp);mpfr_clear(mass);mpfr_clear(neg);
    return nextafter(ans,INFINITY);
}


/* High-precision evaluation of univariate normal CDF at a double argument. */
static double cdf_double(double z){
    if(z<=-12.0) return 0.0;
    if(z>=12.0) return 1.0;
    mpfr_t x,c;
    mpfr_init2(x,PREC);mpfr_init2(c,PREC);
    mpfr_set_d(x,z,MPFR_RNDN); normal_cdf(c,x);
    double ans=mpfr_get_d(c,MPFR_RNDN);
    mpfr_clear(x);mpfr_clear(c); return ans;
}

static double diag_prime(double t, double rho){
    if(t<=0.0) return 1.0;
    if(t>=1.0) return -1.0;
    double z=quantile(t);
    double c=sqrt((1.0-rho)/(1.0+rho));
    return 1.0-2.0*cdf_double(c*z);
}

static double d1_prime(double a,double b,double rho){
    /* derivative of D_rho(a,b) with respect to its first argument */
    if(a<=0.0 || b<=0.0) return 1.0;
    if(a>=1.0 || b>=1.0) return 0.0;
    double x=quantile(a), y=quantile(b), ss=sqrt(1.0-rho*rho);
    return 1.0-cdf_double((y-rho*x)/ss);
}

static double d2_prime(double a,double b,double rho){
    /* derivative of D_rho(a,b) with respect to its second argument */
    if(a<=0.0 || b<=0.0) return 0.0;
    if(a>=1.0 || b>=1.0) return -1.0;
    double x=quantile(a), y=quantile(b), ss=sqrt(1.0-rho*rho);
    return -cdf_double((x-rho*y)/ss);
}

/* Every component of grad L is antitone in both coordinates.  The interval
 * below adds a deliberately large 1e-9 allowance for the conversion of the
 * certified quantile bracket to double and for double construction of the
 * Gaussian arguments; MPFR performs the final CDF evaluation. */
static void grad_interval(double a,double b,
                          double *la_lo,double *la_hi,
                          double *lb_lo,double *lb_hi){
    const double rho_aa=-977403.0/1355500.0;
    const double rho_ba=-sqrt(2135637.0/24580637.0);
    const double rho_bb=-933.0/9067.0;
    const double err=1.0e-9;
    double la=(1493.0/10000.0)*diag_prime(a,rho_aa)
             +(6627.0/10000.0)*d2_prime(b,a,rho_ba)
             -(64713.0/100000.0)*(1.0/1000000.0);
    double lb=(6627.0/10000.0)*d1_prime(b,a,rho_ba)
             +(1880.0/10000.0)*diag_prime(b,rho_bb)
             -(64713.0/100000.0)*(999999.0/1000000.0);
    *la_lo=la-err; *la_hi=la+err; *lb_lo=lb-err; *lb_hi=lb+err;
}

static double local_variation_bound(double a0,double a1,double b0,double b1){
    double ca=0.5*(a0+a1), cb=0.5*(b0+b1);
    double la0,lau,lb0,lbu;
    grad_interval(ca,cb,&la0,&lau,&lb0,&lbu);

    /* Move in a first, then in b. */
    double ga_r=fmax(lau,0.0)*(a1-ca);
    double ga_l=fmax(-la0,0.0)*(ca-a0);
    double gain_a=fmax(ga_r,ga_l);
    double x1,x2,lb_a0_lo,lb_a0_hi,lb_a1_lo,lb_a1_hi;
    grad_interval(a0,cb,&x1,&x2,&lb_a0_lo,&lb_a0_hi);
    grad_interval(a1,cb,&x1,&x2,&lb_a1_lo,&lb_a1_hi);
    double gb_r=fmax(lb_a0_hi,0.0)*(b1-cb);
    double gb_l=fmax(-lb_a1_lo,0.0)*(cb-b0);
    double bound1=gain_a+fmax(gb_r,gb_l);

    /* Move in b first, then in a. */
    double gb0_r=fmax(lbu,0.0)*(b1-cb);
    double gb0_l=fmax(-lb0,0.0)*(cb-b0);
    double gain_b=fmax(gb0_r,gb0_l);
    double la_b0_lo,la_b0_hi,la_b1_lo,la_b1_hi;
    grad_interval(ca,b0,&la_b0_lo,&la_b0_hi,&x1,&x2);
    grad_interval(ca,b1,&la_b1_lo,&la_b1_hi,&x1,&x2);
    double ga2_r=fmax(la_b0_hi,0.0)*(a1-ca);
    double ga2_l=fmax(-la_b1_lo,0.0)*(ca-a0);
    double bound2=gain_b+fmax(ga2_r,ga2_l);
    return nextafter(fmin(bound1,bound2),INFINITY);
}

typedef struct { double a0,a1,b0,b1; int depth; } cell;

static void init_globals(void){
    mpfr_init2(PIc,PREC);mpfr_init2(SQRT2,PREC);mpfr_init2(RHO_AA_LO,PREC);
    mpfr_init2(RHO_BA_LO,PREC);mpfr_init2(RHO_BB_LO,PREC);mpfr_init2(G_ALLOW,PREC);
    mpfr_const_pi(PIc,MPFR_RNDN);
    mpfr_t two,tmp;
    mpfr_init2(two,PREC);mpfr_init2(tmp,PREC);mpfr_set_ui(two,2,MPFR_RNDN);mpfr_sqrt(SQRT2,two,MPFR_RNDN);
    set_frac(RHO_AA_LO,-977403,1355500,MPFR_RNDD); set_frac(RHO_BB_LO,-933,9067,MPFR_RNDD);
    set_frac(tmp,2135637,24580637,MPFR_RNDU); mpfr_sqrt(tmp,tmp,MPFR_RNDU); mpfr_neg(RHO_BA_LO,tmp,MPFR_RNDD);
    mpfr_set_str(G_ALLOW,"1e-12",10,MPFR_RNDU);
    double r0=151.0/200.0; QUAD_ERR_D=16.0*r0*r0*r0/(12.0*TRAP_N*TRAP_N);
    mpfr_clear(two);mpfr_clear(tmp);
}

int main(void){
    init_globals(); qtable=(qentry*)calloc(QHASH_SIZE,sizeof(qentry));
    cell *stack=(cell*)malloc(MAX_STACK*sizeof(cell)); size_t top=0;
    stack[top++]=(cell){0.0,1.0,0.0,1.0,0};
    size_t visited=0,pruned=0; int maxdepth=0; double largest=-DBL_MAX, besta=0,bestb=0, minmargin=DBL_MAX;
    while(top){
        cell c=stack[--top]; visited++; if(c.depth>maxdepth)maxdepth=c.depth;
        double a=0.5*(c.a0+c.a1), b=0.5*(c.b0+c.b1);
        double p=point_upper(a,b); if(p>largest){largest=p;besta=a;bestb=b;}
        double rad=local_variation_bound(c.a0,c.a1,c.b0,c.b1);
        double ub=nextafter(p+rad,INFINITY); double margin=BETA-ub;
        if(margin>=0){pruned++;if(margin<minmargin)minmargin=margin;continue;}
        if(c.depth>=MAX_DEPTH){
            fprintf(stderr,"FAILED at depth %d: cell=[%.17g,%.17g]x[%.17g,%.17g], p=%.17g ub=%.17g beta=%.17g\n",
                    c.depth,c.a0,c.a1,c.b0,c.b1,p,ub,BETA);return 2;
        }
        if(top+2>=MAX_STACK){fprintf(stderr,"stack overflow\n");return 4;}
        if((c.a1-c.a0)>=(c.b1-c.b0)){
            double m=0.5*(c.a0+c.a1);
            stack[top++]=(cell){c.a0,m,c.b0,c.b1,c.depth+1};
            stack[top++]=(cell){m,c.a1,c.b0,c.b1,c.depth+1};
        }else{
            double m=0.5*(c.b0+c.b1);
            stack[top++]=(cell){c.a0,c.a1,c.b0,m,c.depth+1};
            stack[top++]=(cell){c.a0,c.a1,m,c.b1,c.depth+1};
        }
    }
    printf("MPFR adaptive certificate PASSED\n");
    printf("precision bits:             %d\n",PREC);
    printf("trapezoid panels:           %d\n",TRAP_N);
    printf("analytic quadrature error:  %.17g\n",QUAD_ERR_D);
    printf("cells visited:              %zu\n",visited);
    printf("cells pruned:               %zu\n",pruned);
    printf("maximum depth:              %d\n",maxdepth);
    printf("largest point upper bound:  %.17g at (%.17g, %.17g)\n",largest,besta,bestb);
    printf("smallest pruning margin:    %.17g\n",minmargin);
    printf("certified global bound:     L(a,b) <= %.17g\n",BETA);
    printf("UGC hardness ratio:         118590464878885/143151448765848 = %.15f\n",
           118590464878885.0/143151448765848.0);
    free(stack);free(qtable);
    mpfr_clear(PIc);mpfr_clear(SQRT2);mpfr_clear(RHO_AA_LO);mpfr_clear(RHO_BA_LO);mpfr_clear(RHO_BB_LO);mpfr_clear(G_ALLOW);
    return 0;
}
