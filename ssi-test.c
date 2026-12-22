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

/* static int derivative_test(ssi_bvh_t *bvh, double u, double v) */

/* { */
/*   double x[3], xu[3], xv[3], ee, x1[3], x2[3], um, vm ; */

/*   ee = 1e-6 ; */
/*   um = ssi_bvh_u_global(bvh, u) ; */
/*   vm = ssi_bvh_v_global(bvh, v) ; */

/*   ssi_bvh_function(bvh)(um, vm, x, xu, xv, ssi_bvh_surface_data(bvh)) ; */

/*   fprintf(stderr, " x: %lg %lg %lg\n", x [0], x [1], x [2]) ; */
/*   fprintf(stderr, "xu: %lg %lg %lg\n", xu[0], xu[1], xu[2]) ; */
/*   fprintf(stderr, "xv: %lg %lg %lg\n", xv[0], xv[1], xv[2]) ; */
  
/*   ssi_bvh_function(bvh)(um+0.5*ee, vm, x1, NULL, NULL, */
/* 			ssi_bvh_surface_data(bvh)) ; */
/*   ssi_bvh_function(bvh)(um-0.5*ee, vm, x2, NULL, NULL, */
/* 			ssi_bvh_surface_data(bvh)) ; */
/*   fprintf(stderr, "xu: %lg %lg %lg\n", */
/* 	  (x1[0] - x2[0])/ee, (x1[1] - x2[1])/ee, (x1[2] - x2[2])/ee) ; */
/*   ssi_bvh_function(bvh)(um, vm+0.5*ee, x1, NULL, NULL, */
/* 			ssi_bvh_surface_data(bvh)) ; */
/*   ssi_bvh_function(bvh)(um, vm-0.5*ee, x2, NULL, NULL, */
/* 			ssi_bvh_surface_data(bvh)) ; */
/*   fprintf(stderr, "xv: %lg %lg %lg\n", */
/* 	  (x1[0] - x2[0])/ee, (x1[1] - x2[1])/ee, (x1[2] - x2[2])/ee) ; */
  
/*   return 0 ; */
/* } */

/* int compare_segments(const void *a, const void *b, void *data) */

/* { */

/*   return 0 ; */
/* } */

void swap_int(int *a, int *b, int n)

{
  int i, tmp ;

  for ( i = 0 ; i < n ; i ++ ) {
    tmp = a[i] ; a[i] = b[i] ; b[i] = tmp ;
  }
  
  return ;
}

int segments_connected(int *s1, int *s2)

{
  if ( s1[0] == s2[0] ||
       s1[0] == s2[1] ||
       s1[1] == s2[0] ||
       s1[1] == s2[1] ) return 1 ;
  
  return 0 ;
}

int point_in_segment(int *seg, int sstr, int nseg, int p)

{
  int i ;

  for ( i = 0 ; i < nseg ; i ++ ) {
    if ( (seg[sstr*i+0] == p) || (seg[sstr*i+1] == p) ) return i ;
  }
  
  return -1 ;
}

int order_segments(int *seg, int sstr, int nseg, int *ef, int *nfree)

{
  int i, j, ns ;
  
  ns = 0 ;
  if ( nseg == 0 ) return 0 ;
  if ( nfree != 0 ) {
    j = point_in_segment(seg, sstr, nseg, ef[0]) ;
    swap_int(&(seg[0*sstr]), &(seg[j*sstr]), sstr) ;
    if ( seg[1] == ef[0] ) {
      swap_int(&(seg[0]), &(seg[1]), 1) ;
    }
    ef[0] = ef[(*nfree)-1] ; (*nfree) -- ;
    ns ++ ;
  }

  for ( i = 0 ; i < nseg - 1 ; i ++ ) {
    for ( j = i + 1 ; j < nseg ; j ++ ) {
      if ( segments_connected(&(seg[i*sstr]), &(seg[j*sstr])) ) {
	swap_int(&(seg[(i+1)*sstr]), &(seg[j*sstr]), sstr) ;
	if ( seg[i*sstr+1] == seg[(i+1)*sstr+1] ) {
	  swap_int(&(seg[(i+1)*sstr+0]), &(seg[(i+1)*sstr+1]), 1) ;
	}
	ns ++ ;
	break ;
      }
    }
    if ( j == nseg )
      break ;
  }

  /*check if last segment is open*/
  for ( i = 0 ; i < (*nfree) ; i ++ ) {
    if ( (ef[i] == seg[(ns-1)*sstr+0]) || (ef[i] == seg[(ns-1)*sstr+1]) ) {
      ef[i] = ef[(*nfree)-1] ; (*nfree) -- ;
    }
  }
  
  return ns ;
}

int main(int argc, char **argv)

{
  ssi_bvh_t *bvh1, *bvh2 ;
  int depth1, depth2, i, cstr, nc, ncmax, na ;
  int seg[8192], nseg, nsegmax, sstr, ef[128], nfree ;
  double del, u1, v1, u2, v2, c1[8], c2[8] ;
  double *c, x1[3], x2[3], xu[3], xv[3], work[32], tol, *pm ;
  void *sfunc1, *sfunc2 ;
  FILE *output ;
  char ch, *sname ;
  
  depth1 = depth2 = 6 ; del = 1e-6 ; tol = 1e-12 ;

  ncmax = 8192 ; cstr = 7 ; sstr = 3 ; nsegmax = 8192/sstr ;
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
  
  parse_func(ssi_bvh_function(bvh1), &sname, &na) ;
  pm = ssi_bvh_surface_data(bvh1) ;
  fprintf(stderr, "surface 1: %s(", sname) ;
  for ( i = 0 ; i < na-1 ; i ++ ) fprintf(stderr, "%lg,", pm[i]) ;
  fprintf(stderr, "%lg)\n", pm[na-1]) ;
  fprintf(stderr, "    depth: %d\n", ssi_bvh_depth(bvh1)) ;
  parse_func(ssi_bvh_function(bvh2), &sname, &na) ;
  pm = ssi_bvh_surface_data(bvh2) ;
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

  ssi_surface_intersection(bvh1, bvh2, c, cstr, ncmax, &nc, tol,
			   seg, sstr, nsegmax, &nseg, work) ;
  
  ssi_path_free_ends(nc, seg, sstr, nseg, ef, &nfree) ;
  /* fprintf(stderr, "free ends:\n") ; */
  /* for ( i = 0 ; i < nfree ; i ++ ) { */
  /*   fprintf(stderr, "%d\n", ef[i]) ; */
  /* } */

  i = 0 ;
  int j, ns ;
  ns = 1 ;
  while ( ns != 0 ) {
    fprintf(stderr, "%d\n", i) ;
    ns = order_segments(&(seg[i*sstr]), sstr, nseg-i, ef, &nfree) ;
    i += ns ;
  }
  
  ssi_path_free_ends(nc, seg, sstr, nseg, ef, &nfree) ;

  fprintf(stderr, "free ends:\n") ;
  for ( i = 0 ; i < nfree ; i ++ ) {
    fprintf(stderr, "%d\n", ef[i]) ;
  }

  output = fopen("points.dat", "w") ;
  
  for ( i = 0 ; i < nc ; i ++ ) {
    u1 = ssi_bvh_u_global(bvh1,c[i*cstr+0]) ;
    v1 = ssi_bvh_v_global(bvh1,c[i*cstr+1]) ;
    ssi_bvh_function(bvh1)(u1, v1, x1, xu, xv, ssi_bvh_surface_data(bvh1)) ;
    u2 = ssi_bvh_u_global(bvh2,c[i*cstr+2]) ;
    v2 = ssi_bvh_v_global(bvh2,c[i*cstr+3]) ;
    ssi_bvh_function(bvh2)(u2, v2, x2, xu, xv, ssi_bvh_surface_data(bvh2)) ;
    u1 = c[i*cstr+0] ; v1 = c[i*cstr+1] ; u2 = c[i*cstr+2] ; v2 = c[i*cstr+3] ;
    fprintf(output, "%1.16e %1.16e %1.16e %1.16e %1.16e %1.16e %1.16e\n",
	    x1[0], x1[1], x1[2], u1, v1, u2, v2) ;
  }
  
  fclose(output) ;
  
  /* qsort_r(seg, nseg, sstr*sizeof(int), compare_segments, NULL) ; */
  
  output = fopen("segments.dat", "w") ;
  ssi_curve_write_segments(output, seg, sstr, nseg) ;
  fclose(output) ;
  
  return 0 ;
}
