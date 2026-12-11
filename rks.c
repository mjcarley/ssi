#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define ssi_rks_tableau_index(_i) (((_i)*((_i)+1))/2-1)

typedef int (* ssi_rks_func_t)(double t, double *f, double *df,
				int n, void *data) ;

static double tableau_rk4[] ={
  1.0/2.0, 1.0/2.0,
  1.0/2.0, 0.0, 1.0/2.0,
  1.0, 0.0, 0.0, 1.0,
  1.0/6.0, 1.0/3.0, 1.0/3.0, 1.0/6.0
} ;

static double tableau_rkf[] = {
  1.0/4,   1.0/4,
  3.0/8,   3.0/32,      9.0/32,
  12.0/13, 1932.0/2197, -7200.0/2197, 7296.0/2197,
  1.0,     439.0/216,  	-8.0,         3680.0/513, -845.0/4104,
  1.0/2,  -8.0/27, 	2.0, 	     -3544.0/2565, 1859.0/4104,	-11.0/40,

  16.0/135, 0, 6656.0/12825, 28561.0/56430, -9.0/50, 2.0/55,
  25.0/216, 0, 1408.0/2565,  2197.0/4104,   -1.0/5,  0 
} ;

double *ssi_rks_butcher_tableau(int *s)

{
  /* *s = 4 ; return tableau_rk4 ; */

  *s = 6 ; return tableau_rkf ;
  
  return NULL ;
}

static int make_k_table(ssi_rks_func_t func, int n, double t, double h,
			 double *cfft, int s, double *f, void *data,
			 double *y, double *k)

{
  double *a, c ;
  int i, j, l, idx, ret ;

  ret = func(t, f, &(k[0*n]), n, data) ;
  if ( ret != 0 ) return ret ;
  for ( i = 1 ; i < s ; i ++ ) {
    idx = ssi_rks_tableau_index(i) ;
    c = cfft[idx] ;
    a = &(cfft[idx+1]) ;
    memcpy(y, f, n*sizeof(double)) ;
    for ( j = 0 ; j < i ; j ++ ) {
      for ( l = 0 ; l < n ; l ++ ) {
	y[l] += a[j]*h*k[j*n+l] ;
      }
    }
    ret = func(t+c*h, y, &(k[i*n]), n, data) ;
    if ( ret != 0 ) return ret ;    
  }

  return 0 ;
}

int ssi_rks_step(ssi_rks_func_t func, int n, double t, double h,
		  double *cfft, int s, double *f, void *data,
		  double *work, double *err)

{
  double *a, *b, *bs, c, *y, *k ;
  int i, j, l, idx ;

  idx = ssi_rks_tableau_index(s) ;
  b = &(cfft[idx]) ;
  y = work ;
  k = &(y[n]) ;

  i = make_k_table(func, n, t, h, cfft, s, f, data, y, k) ;

  if ( err == NULL && i == 0 ) {
    for ( i = 0 ; i < s ; i ++ ) {
      for ( l = 0 ; l < n ; l ++ ) {
	f[l] += h*b[i]*k[i*n+l] ;
      }
    }

    return 0 ;
  }

  bs = &(b[s]) ;
  memset(err, 0, n*sizeof(double)) ;

  if ( i != 0 ) {
    return i ;
  }
  
  for ( i = 0 ; i < s ; i ++ ) {
    for ( l = 0 ; l < n ; l ++ ) {
      err[l] += h*(b[i]-bs[i])*k[i*n+l] ;
      f[l] += h*b[i]*k[i*n+l] ;
    }
  }
  
  return 0 ;
}
