#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <unistd.h>
#include <string.h>
#include <float.h>

#include "bilinear.h"
#include "praxis.h"
#include "ssi.h"

int sphere_func(double u, double v, double *x, double *xu, double *xv,
		void *data) ;
int cylinder_func(double u, double v, double *x, double *xu, double *xv,
		  void *data) ;
int wing_func(double u, double v, double *x, double *xu, double *xv,
	      void *data) ;

char *progname ;
char *surface_fnames[] = {"sphere", "cylinder", "wing", NULL} ;
void *surface_funcs[]  = {sphere_func, cylinder_func, wing_func, NULL} ;
int   surface_nargs[]  = {4, 5, 5, -1} ;

int sphere_func(double u, double v, double *x, double *xu, double *xv,
		void *data)

{
  double sgn, *c = data ;
  double V, Vv ;
  
  sgn = ( u >= 0 ? 1 : -1 ) ;
  u = fabs(u) ;
  V = sqrt(v)*sqrt(1-v) ;
  x[0] =     2*(u-0.5)*V + 0.5 ;
  x[1] = sgn*2*sqrt(u)*sqrt(1-u)*V ; /*note effect of sgn in
				       derivative w.r.t. u*/
  x[2] =     v ;

  if ( c == NULL ) return 0 ;

  x[0] -= 0.5 ; x[2] -= 0.5 ;

  ssi_vector_scale(x,c[3]) ;
  ssi_vector_shift(x, c) ;

  if ( xu == NULL || xv == NULL ) return 0 ;

  Vv = 0.5*sqrt(1-v)/sqrt(v) - 0.5*sqrt(v)/sqrt(1-v) ;

  xv[0] =     2*(u-0.5)*Vv ;
  xv[1] = sgn*2*sqrt(u)*sqrt(1-u)*Vv ;
  xv[2] =     1.0 ;

  xv[0] *= c[3] ; xv[1] *= c[3] ; xv[2] *= c[3] ; 

  xu[0] = sgn*2*V ;
  /*derivative w.r.t. u generates an extra sgn term which cancels with sgn at
   x[1] above*/
  xu[1] = (sqrt(1-u)/sqrt(u) - sqrt(u)/sqrt(1-u))*V ;
  xu[2] = 0.0 ;
  
  xu[0] *= c[3] ; xu[1] *= c[3] ; xu[2] *= c[3] ; 

  return 0 ;
}

int cylinder_func(double u, double v, double *x, double *xu, double *xv,
		  void *data)

{
  double sgn, *c = data ;

  sgn = ( u >= 0 ? 1 : -1 ) ;
  u = fabs(u) ;
  x[0] =     2*(u-0.5) ;
  x[1] = sgn*2*sqrt(u)*sqrt(1-u) ; /*note effect of sgn in derivative
				     w.r.t. u*/
  x[2] =     v ;

  if ( c == NULL ) return 0 ;

  x[0] *= c[3] ; x[1] *= c[3] ; x[2] *= c[4] ;

  ssi_vector_shift(x, c) ;
  
  if ( xu == NULL || xv == NULL ) return 0 ;

  xv[0] = 0.0 ;
  xv[1] = 0.0 ;
  xv[2] = 1.0 ;

  xv[0] *= c[3] ; xv[1] *= c[3] ; xv[2] *= c[4] ;
  
  xu[0] = sgn*2.0 ;
  /*derivative w.r.t. u generates an extra sgn term which cancels with sgn at
   x[1] above*/
  xu[1] = (sqrt(1-u)/sqrt(u) - sqrt(u)/sqrt(1-u)) ;
  xu[2] = 0.0 ;
  
  xu[0] *= c[3] ; xu[1] *= c[3] ; xu[2] *= c[4] ;   
  
  return 0 ;
}

int wing_func(double u, double v, double *x, double *xu, double *xv,
	      void *data)

{
  double sgn, *c = data, th ;

  th = 0.2 ;
  
  sgn = ( u >= 0 ? 1 : -1 ) ;
  u = fabs(u) ;
  x[2] =     2*(u-0.5) ;
  x[0] = sgn*2*sqrt(u)*(1-u)*th + 0.0*u ;
  x[1] =     v ;

  if ( c == NULL ) return 0 ;

  x[2] *= c[3] ; x[0] *= c[3] ; x[1] *= c[4] ;

  ssi_vector_shift(x, c) ;
  
  if ( xu == NULL || xv == NULL ) return 0 ;

  xv[2] = 0.0 ;
  xv[0] = 0.0 ;
  xv[1] = 1.0 ;

  xv[2] *= c[3] ; xv[0] *= c[3] ; xv[1] *= c[4] ;

  xu[2] = sgn*2.0 ;
  xu[0] = 2.0*(0.5/sqrt(u)*(1-u) - sqrt(u))*th ;
  xu[1] = 0.0 ;
  
  xu[2] *= c[3] ; xu[0] *= c[3] ; xu[1] *= c[4] ;
  /* xu[0] *= c[3] ; xu[1] *= c[3] ; xu[2] *= c[4] ;    */

  return 0 ;
}

static void parse_func(void *func, char **name, int *na)

{
  int i ;
  *name = NULL ; *na = 0 ;

  for ( i = 0 ; surface_fnames[i] != NULL ; i ++ ) {
    if ( surface_funcs[i] == func ) {
      *name = surface_fnames[i] ; *na = surface_nargs[i] ;
      return ;
    }
  }
  
  return ;
}

static void parse_surface(char *arg, void **func, double *c)

{
  char *tok ;
  int i, na ;
  
  tok = strtok(arg, "(), ") ;

  *func = NULL ;
  for ( i = 0 ; surface_fnames[i] != NULL ; i ++ ) {
    if ( strcmp(tok, surface_fnames[i]) == 0 ) {
      *func = surface_funcs[i] ; na = surface_nargs[i] ;
      break ;
    }
  }

  if ( *func == NULL ) {
    fprintf(stderr, "%s: unrecognised surface `%s'\n", progname, arg) ;
    exit(1) ;
  }

  i = 0 ;
  tok = strtok(NULL, "(), ") ;    
  while ( tok != NULL ) {
    /* fprintf(stderr, "%s\n", tok) ; */
    c[i] = atof(tok) ; i ++ ;
    tok = strtok(NULL, "(), ") ;    
  } 

  if ( i != na ) {
    fprintf(stderr,
	    "%s: incorrect number (%d) of parameters for surface\n",
	    progname, i) ;
    exit(1) ;
  }
  
  return ;
}

static double distance4(double *x, double *y)

{
  double d ;

  d =
    (x[0] - y[0])*(x[0] - y[0]) +
    (x[1] - y[1])*(x[1] - y[1]) +
    (x[2] - y[2])*(x[2] - y[2]) +
    (x[3] - y[3])*(x[3] - y[3]) ;    
  
  return d ;
}

static void list_surfaces(void)

{
  fprintf(stderr,
	  "Surface functions:\n"
	  "  sphere(x,y,z,D)\n"
	  "  cylinder(x,y,z,r,L)\n"
	  "  wing(x,y,z,c,L)\n\n"
	  "  (x,y,z) coordinates of centre of sphere, centre of cylinder end,\n"
	  "          or wing section leading edge;\n"
	  "  D       sphere diameter\n"
	  "  L       cylinder or wing length\n"
	  "  c       wing chord\n") ;
  
  return ;
}

static int derivative_test(ssi_bvh_t *bvh, double u, double v)

{
  double x[3], xu[3], xv[3], ee, x1[3], x2[3], um, vm ;

  ee = 1e-6 ;
  um = ssi_bvh_u_global(bvh, u) ;
  vm = ssi_bvh_v_global(bvh, v) ;

  ssi_bvh_function(bvh)(um, vm, x, xu, xv, ssi_bvh_surface_data(bvh)) ;

  fprintf(stderr, " x: %lg %lg %lg\n", x [0], x [1], x [2]) ;
  fprintf(stderr, "xu: %lg %lg %lg\n", xu[0], xu[1], xu[2]) ;
  fprintf(stderr, "xv: %lg %lg %lg\n", xv[0], xv[1], xv[2]) ;
  
  ssi_bvh_function(bvh)(um+0.5*ee, vm, x1, NULL, NULL,
			ssi_bvh_surface_data(bvh)) ;
  ssi_bvh_function(bvh)(um-0.5*ee, vm, x2, NULL, NULL,
			ssi_bvh_surface_data(bvh)) ;
  fprintf(stderr, "xu: %lg %lg %lg\n",
	  (x1[0] - x2[0])/ee, (x1[1] - x2[1])/ee, (x1[2] - x2[2])/ee) ;
  ssi_bvh_function(bvh)(um, vm+0.5*ee, x1, NULL, NULL,
			ssi_bvh_surface_data(bvh)) ;
  ssi_bvh_function(bvh)(um, vm-0.5*ee, x2, NULL, NULL,
			ssi_bvh_surface_data(bvh)) ;
  fprintf(stderr, "xv: %lg %lg %lg\n",
	  (x1[0] - x2[0])/ee, (x1[1] - x2[1])/ee, (x1[2] - x2[2])/ee) ;
  
  return 0 ;
}

static int point_search(double *c, int cstr, int nc, int i, int idx)

{
  int j ;

  for ( j = 0 ; j < nc ; j ++ ) {
    if ( c[j*cstr+i] == idx )
      return j ;
  }

  return -1 ;
}

static void insert_segments(int *s, int *ns, int *id)

{
  int i, j ;

  for ( i = 0 ; i < 4 ; i ++ ) {
    for ( j = i + 1 ; j < 4 ; j ++ ) {
      if ( id[i] != -1 && id[j] != -1 ) {
	s[2*(*ns)+0] = id[i] ;
	s[2*(*ns)+1] = id[j] ;
	(*ns) ++ ;
      }
    }
  }
  
  return ;
}

static void uv_midpoint(double *uv1, double *uv2, double *uv, int *fix)

{
  int i ;
  double dmax ;

  dmax = 0 ;
  for ( i = 0 ; i < 4 ; i ++ ) {
    uv[i] = 0.5*(uv1[i] + uv2[i]) ;
    if ( ABS(uv1[i] - uv2[i]) > dmax ) {
      dmax = ABS(uv1[i] - uv2[i]) ;
      *fix = i ;
    }
  }

  /* for ( i = 2 ; i < 4 ; i ++ ) { */
  /*   uv[i] = 0.5*(uv1[i] + uv2[i]) ; */
  /* }   */
  
  return ;
}

static double refine_func(double *x, int n, void *d)

{
  void **data = d ;
  ssi_bvh_t *bvh1 = data[0] ;
  ssi_bvh_t *bvh2 = data[1] ;
  double uvfix = *((double *)data[2]) ;
  int fix = *((int *)data[3]) ;
  int i ;
  double uv[4], u1, v1, u2, v2, x1[3], x2[3], R ;

  uv[fix] = uvfix ;
  for ( i = 0 ; i < fix ; i ++ ) {
    uv[i] = x[i] ;
  }
  for ( i = fix+1 ; i < 4 ; i ++ ) {
    uv[i] = x[i-1] ;
  }
  
  u1 = ssi_bvh_u_global(bvh1,uv[0]) ; v1 = ssi_bvh_v_global(bvh1,uv[1]) ;
  u2 = ssi_bvh_u_global(bvh2,uv[2]) ; v2 = ssi_bvh_v_global(bvh2,uv[3]) ;

  bvh1->sfunc(u1, v1, x1, NULL, NULL, bvh1->sdata) ;
  bvh2->sfunc(u2, v2, x2, NULL, NULL, bvh2->sdata) ;  

  R = ssi_vector_distance2(x1, x2) ;
  
  return R ;
}

static int refine_intersection(ssi_bvh_t *bvh1, ssi_bvh_t *bvh2,
			       double *uvst, double tol, int n,
			       int fix, double *work)

{
  double h0, x[3], r ;
  int i, nc ;
  void *data[8] ;

  if ( tol == 0 ) return 0 ;

  nc = ( fix < 4 ? 3 : 4 ) ;
  
  data[0] = bvh1 ; data[1] = bvh2 ; data[3] = &fix ;
  data[2] = &(uvst[fix]) ;
  for ( i =       0 ; i < fix ; i ++ ) x[i  ] = uvst[i] ;
  for ( i = fix + 1 ; i <   4 ; i ++ ) x[i-1] = uvst[i] ;

  h0 = 1.0/n ;
  
  r = praxis(tol, h0, nc, 0, x, refine_func, data, work) ;

  for ( i =       0 ; i < fix ; i ++ ) uvst[i] = x[i  ] ;
  for ( i = fix + 1 ; i <   4 ; i ++ ) uvst[i] = x[i-1] ;

  if ( r > tol ) return 1 ;

  if ( uvst[0] < 0 || uvst[0] > 1 ) return 1 ;
  if ( uvst[1] < 0 || uvst[1] > 1 ) return 1 ;
  if ( uvst[2] < 0 || uvst[2] > 1 ) return 1 ;
  if ( uvst[3] < 0 || uvst[3] > 1 ) return 1 ;
  
  return 0 ;
}

int ssi_surface_surface_intersection_segments(ssi_bvh_t *bvh1, ssi_bvh_t *bvh2,
					      double *c, int cstr, int *nc,
					      int ncmax,
					      double tol,
					      int *seg, int *nseg,
					      double *work)

{
  int n, i, j, k, id[4], idx, nn ;
  double len, lj, lk ;
  
  n = (1 << bvh2->depth) ;

  for ( i = 0 ; i < n ; i ++ ) {
    for ( j = 0 ; j < n ; j ++ ) {
      idx = (j+0)*(n+1) + i ;
      id[0] = point_search(c, cstr, *nc, 4, (double)idx) ;
      idx = (i+1)*(n+1) + j + (n+1)*(n+1) ;
      id[1] = point_search(c, cstr, *nc, 4, (double)idx) ;
      idx = (j+1)*(n+1) + i ;
      id[2] = point_search(c, cstr, *nc, 4, (double)idx) ;
      idx = (i+0)*(n+1) + j + (n+1)*(n+1) ;
      id[3] = point_search(c, cstr, *nc, 4, (double)idx) ;

      insert_segments(seg, nseg, id) ;
      
    }
  }

  /* return 0 ; */
  
  /*split and check segments*/
  nn = *nseg ;
  for ( i = 0 ; i < nn ; i ++ ) {
    int fix, r ;
    j = seg[2*i+0] ; k = seg[2*i+1] ;
    uv_midpoint(&(c[j*cstr]), &(c[k*cstr]), &(c[(*nc)*cstr]), &fix) ;
    r = refine_intersection(bvh1, bvh2, &(c[(*nc)*cstr]), tol, n, fix, work) ;
    len =
      sqrt((c[j*cstr+2] - c[k*cstr+2])*(c[j*cstr+2] - c[k*cstr+2]) +
	   (c[j*cstr+3] - c[k*cstr+3])*(c[j*cstr+3] - c[k*cstr+3])) ;
    lj =
      sqrt((c[j*cstr+2] - c[(*nc)*cstr+2])*(c[j*cstr+2] - c[(*nc)*cstr+2]) +
	   (c[j*cstr+3] - c[(*nc)*cstr+3])*(c[j*cstr+3] - c[(*nc)*cstr+3])) ;
    lk =
      sqrt((c[(*nc)*cstr+2] - c[k*cstr+2])*(c[(*nc)*cstr+2] - c[k*cstr+2]) +
	   (c[(*nc)*cstr+3] - c[k*cstr+3])*(c[(*nc)*cstr+3] - c[k*cstr+3])) ;
    
    if ( r == 0  &&( lj + lk < 3.0*len) ) {      
	seg[2*i+1] = (*nc) ;
	seg[2*(*nseg)+0] = (*nc) ;
	seg[2*(*nseg)+1] = k ;
	(*nseg) ++ ;
	(*nc) ++ ;
    } else {
      /* seg[2*i+0] = seg[2*((*nseg)-1)+0] ; */
      /* seg[2*i+1] = seg[2*((*nseg)-1)+1] ; */
      /* (*nseg) -- ; */
      /* i -- ; */
      seg[2*i+0] = seg[2*i+1] = -1 ;
    }
  }
  
  return 0 ;
}

static void points_in_box(double *c, int cstr, int nc, int nb, int i, int j,
			  int *box, int *nbox)

{
  int k ;
  double nu, nv ;
  
  *nbox = 0 ;

  for ( k = 0 ; k < nc ; k ++ ) {
    nu = c[k*cstr+0]*nb ; nv = c[k*cstr+1]*nb ;
    if ( (nu >= i) && (nu <= i+1) && (nv >= j) && (nv <= j+1) ) {
      box[(*nbox)] = k ; (*nbox) ++ ;
    }
  }

  if ( (*nbox) > 2 ) fprintf(stderr, "*\n") ;
  
  return ;
}

static void segment_free_ends(int np, int *s, int sstr, int ns,
			      int *free, int *nf)

{
  int i, j, n ;

  *nf = 0 ;
  for ( i = 0 ; i < np ; i ++ ) {
    n = 0 ;
    for ( j = 0 ; j < ns ; j ++ ) {
      if ( (s[sstr*j+0] == i) || (s[sstr*j+1] == i) ) n ++ ;
    }
    if ( n == 1 ) {
      free[(*nf)] = i ;
      (*nf) ++ ;
    }
  }
  
  return ;
}

static void swap_double_array(double *a, double *b, int n)

{
  int i ;
  double tmp ;

  for ( i = 0 ; i < n ; i ++ ) {
    tmp = a[i] ; a[i] = b[i] ; b[i] = tmp ;
  }
  
  return ;
}

int main(int argc, char **argv)

{
  ssi_bvh_t *bvh1, *bvh2 ;
  int depth1, depth2, i, j, k, l, cstr, nc, ncmax, nd, p[8192], na ;
  int dup[64], brks[64], nb, j0min, j1min, k0min, k1min ;
  int seg[8192], nseg, sstr, boxes[1024], nbox, free[128], nfree ;
  int jumps[128], njumps ;
  double del, u1, v1, u2, v2, c1[8], c2[8], *p0, *p1, *q0, *q1, uv[4] ;
  double *c, x1[3], x2[3], xu[3], xv[3], work[8192], tol, *pm ;
  double d0min, d1min, d0, d1 ;
  double len, n1[3], n2[3], crv[3] ;
  void *sfunc1, *sfunc2, *qdata[8] ;
  FILE *output ;
  char ch, *sname ;
  
  depth1 = depth2 = 6 ; del = 1e-6 ; tol = 1e-12 ;

  ncmax = 8192 ; cstr = 7 ; sstr = 3 ;
  progname = argv[0] ;

  /*defaults for basic testing*/
  /*sphere parameters (centre, radius)*/
  sfunc1 = sphere_func ;
  c1[0] =  0.3 ; c1[1] = 0.4 ; c1[2] = -0.1 ; c1[3] = 1.4 ;
  /*cylinder parameters (origin,radius,height)*/
  sfunc2 = cylinder_func ;
  c2[0] = 0.4 ; c2[1] = 0.1 ; c2[2] = -1.1 ; c2[3] = 0.5 ; c2[4] = 2.0 ;

  while ( (ch = getopt(argc, argv, "D:d:lS:s:t:")) != EOF ) {
    switch ( ch ) {
    default: fprintf(stderr,
		     "%s: unrecognised option `%c'\n", progname, ch) ;
      exit(1) ;
      break ;
    case 'D': depth1 = atoi(optarg) ; break ;
    case 'd': depth2 = atoi(optarg) ; break ;
    case 'l': list_surfaces() ; return 0 ; break ;
    case 'S': parse_surface(optarg, &sfunc1, c1) ; break ;
    case 's': parse_surface(optarg, &sfunc2, c2) ; break ;
    case 't': tol = atof(optarg) ; break ;
    }
  }

  c = (double *)malloc(ncmax*cstr*sizeof(double)) ;

  bvh1 = ssi_bvh_new(depth1) ; bvh2 = ssi_bvh_new(depth2) ;
  
  ssi_bvh_umin(bvh1) = -1 ; ssi_bvh_umax(bvh1) =  1 ;
  ssi_bvh_mapping_u(bvh1) = ssi_mapping_split_cosine ;
  ssi_bvh_mapping_v(bvh1) = ssi_mapping_cosine ;

  ssi_bvh_umin(bvh2) = -1 ; ssi_bvh_umax(bvh2) =  1 ;
  ssi_bvh_mapping_u(bvh2) = ssi_mapping_split_cosine ;
  ssi_bvh_mapping_v(bvh2) = ssi_mapping_cosine ;

  ssi_bvh_fill_grid(bvh1, sfunc1, c1) ;
  ssi_bvh_fill_grid(bvh2, sfunc2, c2) ;
  
  parse_func(ssi_bvh_function(bvh1), &sname, &na) ; pm = ssi_bvh_surface_data(bvh1) ;
  fprintf(stderr, "surface 1: %s(", sname) ;
  for ( i = 0 ; i < na-1 ; i ++ ) fprintf(stderr, "%lg,", pm[i]) ;
  fprintf(stderr, "%lg)\n", pm[na-1]) ;
  fprintf(stderr, "    depth: %d\n", ssi_bvh_depth(bvh1)) ;
  parse_func(ssi_bvh_function(bvh2), &sname, &na) ; pm = ssi_bvh_surface_data(bvh2) ;
  fprintf(stderr, "surface 2: %s(", sname) ;
  for ( i = 0 ; i < na-1 ; i ++ ) fprintf(stderr, "%lg,", pm[i]) ;
  fprintf(stderr, "%lg)\n", pm[na-1]) ;
  fprintf(stderr, "    depth: %d\n", ssi_bvh_depth(bvh2)) ;

  fprintf(stderr, "intersection tolerance %lg\n", tol) ;

  /* derivative_test(bvh1, 0.3, 0.3) ; fprintf(stderr, "\n") ; */
  /* derivative_test(bvh1, 0.8, 0.3) ; fprintf(stderr, "\n") ; */
  /* derivative_test(bvh2, 0.3, 0.3) ; fprintf(stderr, "\n") ; */
  /* derivative_test(bvh2, 0.8, 0.3) ; fprintf(stderr, "\n") ; */

  /* return 0 ; */

  for ( i = ssi_bvh_depth(bvh1) ; i >= 0 ; i -- ) {
    ssi_bvh_make_bboxes(bvh1, i, del) ;
  }
  for ( i = ssi_bvh_depth(bvh2) ; i >= 0 ; i -- ) {
    ssi_bvh_make_bboxes(bvh2, i, del) ;
  }

  output = fopen("bvh1.dat", "w") ;
  ssi_bvh_write_grid(output, bvh1) ;
  fclose(output) ;

  output = fopen("bvh2.dat", "w") ;
  ssi_bvh_write_grid(output, bvh2) ;
  fclose(output) ;

  output = fopen("boxes.dat", "w") ;
  ssi_bvh_write_bboxes(output, bvh1, ssi_bvh_depth(bvh1)-1) ;
  fclose(output) ;

  nc = 0 ; nd = 0 ; 
  ssi_surface_surface_intersection_points(bvh1, bvh2, c, cstr, &nc, ncmax,
					  tol, 0, work) ;
  nd = nc ;
  fprintf(stderr, "%d points\n", nc) ;
  ssi_surface_surface_intersection_points(bvh2, bvh1, c, cstr, &nc, ncmax,
					  tol, 0, work) ;
  fprintf(stderr, "%d points\n", nc) ;
  nb = 1 << bvh1->depth ;

  nseg = 0 ;
  for ( i = 0 ; i < nb ; i ++ ) {
    for ( j = 0 ; j < nb ; j ++ ) {
      points_in_box(c, cstr, nd, nb, i, j, boxes, &nbox) ;
      for ( k = 0 ; k < nbox ; k ++ ) {
	for ( l = k + 1 ; l < nbox ; l ++ ) {
	  /*ignore spuriously long segments*/
	  if ( distance4(&(c[boxes[k]*cstr]), &(c[boxes[l]*cstr])) < 0.5 ) {
	    seg[sstr*nseg+0] = boxes[k] ; seg[sstr*nseg+1] = boxes[l] ; nseg ++ ;
	  }
	}
      }
    }
  }

  fprintf(stderr, "%d segments\n", nseg) ;

  for ( i = nd ; i < nc ; i ++ ) {
    swap_double_array(&(c[cstr*i+0]), &(c[cstr*i+2]), 2) ;
  }

  for ( i = nd ; i < nc ; i ++ ) {
    int smin ;
    double tmin, r2min ;
    
    ssi_curve_nearest_segment(c, cstr, seg, sstr, nseg, &(c[i*cstr]), &smin,
			      &tmin, &r2min) ;
    if ( (tmin > 0.0) && (tmin < 1.0) ) {
      /*insert point and split segment*/
      seg[sstr*nseg+1] = seg[sstr*smin+1] ;
      seg[sstr*smin+1] = seg[sstr*nseg+0] = i ;
      nseg ++ ;
    } else {
      /* fprintf(stderr, "Hello %d\n", i) ; */
      if ( tmin == 0 ) {
	seg[sstr*nseg+0] = i ; seg[sstr*nseg+1] = seg[sstr*smin+0] ;
      } else {
	seg[sstr*nseg+0] = i ; seg[sstr*nseg+1] = seg[sstr*smin+1] ;
      }
      nseg ++ ;
    }
  }
  
  segment_free_ends(nc, seg, sstr, nseg, free, &nfree) ;

  fprintf(stderr, "free ends:\n") ;
  for ( i = 0 ; i < nfree ; i ++ ) {
    fprintf(stderr, "%d\n", free[i]) ;
  }

  output = fopen("points.dat", "w") ;
  
  for ( i = 0 ; i < nc ; i ++ ) {
    u1 = ssi_bvh_u_global(bvh1,c[i*cstr+0]) ;
    v1 = ssi_bvh_v_global(bvh1,c[i*cstr+1]) ;
    ssi_bvh_function(bvh1)(u1, v1, x1, xu, xv, ssi_bvh_surface_data(bvh1)) ;
    u2 = ssi_bvh_u_global(bvh2,c[i*cstr+2]) ;
    v2 = ssi_bvh_v_global(bvh2,c[i*cstr+3]) ;
    ssi_bvh_function(bvh2)(u2, v2, x2, xu, xv, ssi_bvh_surface_data(bvh2)) ;
    ssi_vector_cross(n2, xu, xv) ;
    u1 = c[i*cstr+0] ;
    v1 = c[i*cstr+1] ;
    u2 = c[i*cstr+2] ;
    v2 = c[i*cstr+3] ;
    fprintf(output, "%1.16e %1.16e %1.16e %1.16e %1.16e %1.16e "
	    "%1.16e %1.16e %1.16e %1.16e\n",
	    x1[0], x1[1], x1[2],
	    u1, v1, u2, v2,
	    c[i*cstr+4], c[i*cstr+5], c[i*cstr+6]) ;
	    /* n1[0], n1[1], n1[2], */
	    /* n2[0], n2[1], n2[2]) ; */
  }
  
  fclose(output) ;

  output = fopen("segments.dat", "w") ;
  for ( i = 0 ; i < nseg ; i ++ ) {
    if ( seg[sstr*i+0] != -1 )
      fprintf(output, "%d %d\n", seg[sstr*i+0], seg[sstr*i+1]) ;
  }

  fclose(output) ;
  
  return 0 ;
}
