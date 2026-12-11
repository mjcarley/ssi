#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include <float.h>

#include "bilinear.h"
#include "praxis.h"

#include "ssi.h"

typedef int (* ssi_rks_func_t)(double t, double *f, double *df,
				int n, void *data) ;

int ssi_rks_step(ssi_rks_func_t func, int n, double t, double h,
		  double *cfft, int s, double *f, void *data,
		 double *work, double *err) ;
double *ssi_rks_butcher_tableau(int *s) ;

void qsort_r(void *base, size_t nmemb, size_t size,
	     int (*compar)(const void *, const void *, void *),
	     void *arg);

/**
 * @ingroup functions
 *
 * @{
 * 
 */

static void swap_double_array(double *a, double *b, int n)

{
  int i ;
  double tmp ;

  for ( i = 0 ; i < n ; i ++ ) {
    tmp = a[i] ; a[i] = b[i] ; b[i] = tmp ;
  }
  
  return ;
}

/** 
 * Linear mapping of coordinate, \f$u'=u_{\min}+(u_{\max}-u_{\min})u\f$
 * 
 * @param u input parameter \f$0\leq u \leq 1\f$;
 * @param du if not NULL, contains derivative of mapping on exit;
 * @param data pointer to double array of \f$[u_{\min}, u_{\max}]\f$
 * 
 * @return mapped coordinate \f$u'\f$.
 */

double ssi_mapping_linear(double u, double *du, void *data)

{
  double *ulim = data ;
  double um ;

  /* fprintf(stderr, "untested code\n") ; */
  /* exit(1) ; */
  
  um = ulim[0] + u*(ulim[1] - ulim[0]) ;

  if ( du == NULL ) return um ;

  *du = ulim[1] - ulim[0] ;
  
  return um ;
}

/** 
 * Cosine mapping of coordinate, \f$u'=(1+\cos\theta)/2\f$, 
 * \f$\theta=\pi(1+u)\f$
 * 
 * @param u input parameter \f$0\leq u \leq 1\f$;
 * @param data not used, can be NULL.
 * 
 * @return mapped coordinate \f$u'\f$.
 */

double ssi_mapping_cosine(double u, double *du, void *data)

{
  double th ;
  double um ;

  th = M_PI + u*M_PI ;
  um = 0.5*(1+cos(th)) ;
  
  if ( du == NULL ) return um ;

  *du = -0.5*M_PI*sin(th) ;
  
  return um ;
}

/** 
 * Split cosine mapping of coordinate, \f$u'=(\cos\theta - 1)/2\f$, 
 * \f$u<1/2\f$, \f$u'=(1-\cos\theta)/2\f$, \f$u\geq 1/2\f$, 
 * \f$\theta=2\pi(u-1/2)\f$, 
 * 
 * @param u input parameter \f$0\leq u \leq 1\f$;
 * @param data not used, can be NULL.
 * 
 * @return mapped coordinate \f$u'\f$.
 */

double ssi_mapping_split_cosine(double u, double *du, void *data)

{
  double th ;
  double um, d ;

  if ( u < 0.5  ) {
    th = 2.0*(u - 0.5)*M_PI ;
    um = 0.5*(cos(th) - 1) ;
    d  = -0.5*sin(th)*2.0*M_PI ;
  } else {
    th = 2.0*(u - 0.5)*M_PI ;
    um = 0.5*(1.0 - cos(th)) ;
    d  = 0.5*sin(th)*2.0*M_PI ;
  }

  if ( du == NULL ) return um ;

  *du = d ;
  
  return um ;
}

/** 
 * Allocate a new Bounding Volume Hierarchy.
 * 
 * @param depth maximum depth of tree in BVH.
 * 
 * @return pointer to newly allocated ::ssi_bvh_t.
 */

ssi_bvh_t *ssi_bvh_new(int depth)

{
  ssi_bvh_t *b ;
  int h, nb, nbt, np ;
  
  b = (ssi_bvh_t *)malloc(sizeof(ssi_bvh_t)) ;

  for ( h = nbt = 0 ; h <= depth ; h ++ ) {
    /*number of boxes at this level*/
    nb = (1 << h) ; nb *= nb ;
    b->off[h] = nbt ;
    nbt += nb ;
  }

  /*number of points in sampled surface*/
  np = (1 << depth) + 1 ; np *= np ;
  
  b->x = (double *)malloc((np + 2*nbt)*3*sizeof(double)) ;
  b->xb = &(b->x[3*np]) ;
  
  ssi_bvh_umin(b) = 0 ; ssi_bvh_umax(b) = 1 ;
  ssi_bvh_vmin(b) = 0 ; ssi_bvh_vmax(b) = 1 ;

  b->depth = depth ;

  /* ssi_bvh_mapping_u(b) = SSI_MAPPING_LINEAR ; */
  /* ssi_bvh_mapping_v(b) = SSI_MAPPING_LINEAR ; */
  ssi_bvh_mapping_u(b) = ssi_mapping_linear ;
  ssi_bvh_mapping_data_u(b) = &(ssi_bvh_umin(b)) ;
  ssi_bvh_mapping_v(b) = ssi_mapping_linear ;
  ssi_bvh_mapping_data_v(b) = &(ssi_bvh_vmin(b)) ;
  
  return b ;
}

/** 
 * Fill the surface grid of a Bounding Volume Hierarchy.
 * 
 * @param bvh BVH to be filled;
 * @param sfunc ::ssi_surface_func_t to evaluate surface positions;
 * @param data data to pass to \a sfunc.
 * 
 * @return 0 on success.
 */

int ssi_bvh_fill_grid(ssi_bvh_t *bvh, ssi_surface_func_t sfunc, void *data)

{
  int i, j, n, ret ;
  double u, v ;
  ssi_mapping_func_t umfunc, vmfunc ;
  void *umdata, *vmdata ;
  
  umfunc = ssi_bvh_mapping_u(bvh) ;
  umdata = ssi_bvh_mapping_data_u(bvh) ;
  vmfunc = ssi_bvh_mapping_v(bvh) ;
  vmdata = ssi_bvh_mapping_data_v(bvh) ;
  
  n = 1 << bvh->depth ;
  for ( i = 0 ; i <= n ; i ++ ) {
    u = umfunc((double)i/n, NULL, umdata) ;
    for ( j = 0 ; j <= n ; j ++ ) {
      v = vmfunc((double)j/n, NULL, vmdata) ;
      if ( (ret = sfunc(u, v, &(bvh->x[(i*(n+1)+j)*3]), NULL, NULL, data)) ) {
	return ret ;
      }
    }
  }

  bvh->sfunc = sfunc ; bvh->sdata = data ;
  
  return 0 ;
}

/** 
 * Write the nodes of a surface grid to file.
 * 
 * @param f FILE pointer to which to write data;
 * @param bvh ::ssi_bvh_t which has had its grid points allocated using 
 * ::ssi_bvh_fill_grid; 
 * 
 * @return 0 on success.
 */

int ssi_bvh_write_grid(FILE *f, ssi_bvh_t *bvh)

{
  int i, j, n ;
  double u, v, *x ;

  n = 1 << bvh->depth ;
  for ( i = 0 ; i <= n ; i ++ ) {
    u = ssi_bvh_u_global(bvh, (double)i/n) ;
    for ( j = 0 ; j <= n ; j ++ ) {
      v = ssi_bvh_v_global(bvh, (double)j/n) ;
      x = &(bvh->x[(i*(n+1)+j)*3]) ;
      fprintf(f, "%1.16e %1.16e %1.16e %1.16e %1.16e\n",
	      x[0], x[1], x[2], u, v) ;
    }
  }

  return 0 ;
}

/** 
 * Write a surface grid to file.
 * 
 * @param f FILE pointer to which to write surface;
 * @param sfunc surface function to be evaluated;
 * @param data data to pass to \a sfunc;
 * @param umin minimum value of u for surface nodes;
 * @param umax maximum value of u for surface nodes;
 * @param vmin minimum value of v for surface nodes;
 * @param vmax maximum value of v for surface nodes;
 * @param nu number of grid points in u;
 * @param nv number of grid points v;
 * 
 * @return 0 on success.
 */

int ssi_surface_write_grid(FILE *f, 
			   ssi_surface_func_t sfunc, void *data,
			   double umin, double umax,
			   double vmin, double vmax,
			   int nu, int nv)

{
  int i, j ;
  double u, v, x[3] ;

  for ( i = 0 ; i <= nu ; i ++ ) {
    u = umin + (umax - umin)*i/nu ;
    for ( j = 0 ; j <= nv ; j ++ ) {
      v = vmin + (vmax - vmin)*j/nv ;
      sfunc(u, v, x, NULL, NULL, data) ;
      fprintf(f, "%1.16e %1.16e %1.16e %1.16e %1.16e\n",
	      x[0], x[1], x[2], u, v) ;
    }
  }

  return 0 ;
}

/** 
 * Find coordinates for bounding box containing bilinear patch
 * 
 * @param x1 coordinate of patch corner;
 * @param x2 coordinate of patch corner;
 * @param x3 coordinate of patch corner;
 * @param x4 coordinate of patch corner;
 * @param del increment by which to expand box to contain patch corners;
 * @param b1 on exit, contains minimum coordinates of bounding box;
 * @param b2 on exit, contains maximum coordinates of bounding box;
 * 
 * @return 0 on success.
 */

int ssi_bvh_patch_bbox(double *x1, double *x2, double *x3, double *x4,
		       double del, double *b1, double *b2)

{
  double xmin, xmax, ymin, ymax, zmin, zmax ;

  xmin = MIN(x1[0],MIN(x2[0],MIN(x3[0],x4[0]))) ;
  xmax = MAX(x1[0],MAX(x2[0],MAX(x3[0],x4[0]))) ;
  ymin = MIN(x1[1],MIN(x2[1],MIN(x3[1],x4[1]))) ;
  ymax = MAX(x1[1],MAX(x2[1],MAX(x3[1],x4[1]))) ;
  zmin = MIN(x1[2],MIN(x2[2],MIN(x3[2],x4[2]))) ;
  zmax = MAX(x1[2],MAX(x2[2],MAX(x3[2],x4[2]))) ;

  b1[0] = xmin - del ; b1[1] = ymin - del ; b1[2] = zmin - del ;
  b2[0] = xmax + del ; b2[1] = ymax + del ; b2[2] = zmax + del ;
  
  return 0 ;
}

/** 
 * Generate bounding boxes in Bounding Volume Hierarchy.
 *
 * When \a level is equal to tree depth, bounding boxes are generated
 * to contain surface patches; at other levels, bounding boxes contain
 * boxes at next level of tree.
 * 
 * @param bvh ::ssi_bvh_t with surface initialised;
 * @param level level at which to find bounding boxes;
 * @param del expansion increment of bounding boxes.
 * 
 * @return 0 on success.
 */

int ssi_bvh_make_bboxes(ssi_bvh_t *bvh, int level, double del)

{
  int i, j, i1, j1, idx, idx1, idx2, idx3, idx4, n, off, off1, n1 ;
  double xmin, xmax, ymin, ymax, zmin, zmax ;

  off = bvh->off[level] ;
  n = 1 << level ;
  if ( level == bvh->depth ) {
    /*at full tree depth, we have to box the surface patches*/
    for ( i = 0 ; i < n ; i ++ ) {
      for ( j = 0 ; j < n ; j ++ ) {
	idx  = off + i*n + j ;
	idx1 = (i+0)*(n+1) + j + 0 ;
	idx2 = (i+1)*(n+1) + j + 0 ;
	idx3 = (i+1)*(n+1) + j + 1 ;
	idx4 = (i+0)*(n+1) + j + 1 ;
	ssi_bvh_patch_bbox(&(bvh->x[3*idx1]),
			   &(bvh->x[3*idx2]),
			   &(bvh->x[3*idx3]),
			   &(bvh->x[3*idx4]),
			   del,
			   &(bvh->xb[6*idx+0]),
			   &(bvh->xb[6*idx+3])) ;
      }
    }

    return 0 ;
  }

  /*at higher levels we box the boxes at the next level down*/
  off1 = bvh->off[level+1] ;
  n1   = 1 << (level + 1) ;
  for ( i = 0 ; i < n ; i ++ ) {
    for ( j = 0 ; j < n ; j ++ ) {
      idx  = off + i*n + j ;
      idx1 = off1 + (2*i+0)*n1 + 2*j + 0 ;
      xmin = bvh->xb[6*idx1+0] ;
      ymin = bvh->xb[6*idx1+1] ;
      zmin = bvh->xb[6*idx1+2] ;
      xmax = bvh->xb[6*idx1+3] ;
      ymax = bvh->xb[6*idx1+4] ;
      zmax = bvh->xb[6*idx1+5] ;

      for ( i1 = 0 ; i1 < 2 ; i1 ++ ) {
	for ( j1 = 0 ; j1 < 2 ; j1 ++ ) {
	  idx1 = off1 + (2*i+i1)*n1 + 2*j + j1 ;
	  xmin = MIN(xmin,bvh->xb[6*idx1+0]) ;
	  ymin = MIN(ymin,bvh->xb[6*idx1+1]) ;
	  zmin = MIN(zmin,bvh->xb[6*idx1+2]) ;
	  xmax = MAX(xmax,bvh->xb[6*idx1+3]) ;
	  ymax = MAX(ymax,bvh->xb[6*idx1+4]) ;
	  zmax = MAX(zmax,bvh->xb[6*idx1+5]) ;
	}
      }

      bvh->xb[6*idx+0] = xmin ;
      bvh->xb[6*idx+1] = ymin ;
      bvh->xb[6*idx+2] = zmin ;
      bvh->xb[6*idx+3] = xmax ;
      bvh->xb[6*idx+4] = ymax ;
      bvh->xb[6*idx+5] = zmax ;
    }
  }
  
  return 0 ;
}

/** 
 * Write bounding boxes to file.
 *
 * Each line of output file contains point of minimum coordinates and
 * maximum coordinates, six real values per line.
 * 
 * @param f FILE pointer to which to write data;
 * @param bvh ::ssi_bvh_t whose bounding boxes are to be written;
 * @param level level whose bounding boxes are to be written.
 * 
 * @return 0 on success.
 */

int ssi_bvh_write_bboxes(FILE *f, ssi_bvh_t *bvh, int level)

{
  int i, j, idx, n, off ;

  off = bvh->off[level] ;
  n = 1 << level ;
  for ( i = 0 ; i < n ; i ++ ) {
    for ( j = 0 ; j < n ; j ++ ) {
      idx  = off + i*n + j ;
      fprintf(f, "%1.16e %1.16e %1.16e %1.16e %1.16e %1.16e\n",
	      bvh->xb[6*idx+0], bvh->xb[6*idx+1], bvh->xb[6*idx+2], 
	      bvh->xb[6*idx+3], bvh->xb[6*idx+4], bvh->xb[6*idx+5]) ;
    }
  }
  
  return 0 ;
}

/** 
 * Test for intersection of a ray with an axis-aligned bounding box
 * (slab) using method of Peter Shirley, Ingo Wald & Adam Marrs, Ray
 * Axis-Aligned Bounding Box Intersection, 2021, 
 * https://doi.org/10.1007/978-1-4842-7185-8_2
 * 
 * @param p0 minimum corner of bounding box;
 * @param p1 maximum corner of bounding box;
 * @param orig origin of ray
 * @param invr inverse of ray directions \f$(1/r_{1},1/r_{2},1/r_{3}\f$; 
 * @param rtmin minimum value of ray parameter for intersection;
 * @param rtmax maximum value of ray parameter for intersection;
 * 
 * @return 0 if no intersection, 1 otherwise.
 */

int ssi_bbox_ray_slab_test(double *p0, double *p1,
			   double *orig, double *invr,
			   double rtmin, double rtmax)

{
  /*
   * from Peter Shirley, Ingo Wald & Adam Marrs, Ray Axis-Aligned
   * Bounding Box Intersection, 2021
   * 
   * https://doi.org/10.1007/978-1-4842-7185-8_2
   * 
   */
  double tlower[3], tupper[3], tmins[4], tmaxes[4], tboxmin, tboxmax ;

  tlower[0] = (p0[0] - orig[0])*invr[0] ;
  tlower[1] = (p0[1] - orig[1])*invr[1] ;
  tlower[2] = (p0[2] - orig[2])*invr[2] ;
  tupper[0] = (p1[0] - orig[0])*invr[0] ;
  tupper[1] = (p1[1] - orig[1])*invr[1] ;
  tupper[2] = (p1[2] - orig[2])*invr[2] ;

  tmins[0] = MIN(tlower[0], tupper[0]) ; tmaxes[0] = MAX(tlower[0], tupper[0]) ;
  tmins[1] = MIN(tlower[1], tupper[1]) ; tmaxes[1] = MAX(tlower[1], tupper[1]) ;
  tmins[2] = MIN(tlower[2], tupper[2]) ; tmaxes[2] = MAX(tlower[2], tupper[2]) ;
  tmins[3] =                     rtmin ; tmaxes[3] =                     rtmax ;

  tboxmin = MAX(tmins[0],MAX(tmins[1],MAX(tmins[2],tmins[3]))) ;
  tboxmax = MIN(tmaxes[0],MIN(tmaxes[1],MIN(tmaxes[2],tmaxes[3]))) ;
  
  return tboxmin < tboxmax ;
}

static int intersection_check(ssi_bvh_t *bvh, int level, int nb,
			      int i, int j,
			      double *orig, double *r, double *invr,
			      double rtmin, double rtmax, 
			      int *hits, double *uvhits, int uvstr,
			      int *nhits)

{
  int idx = i*nb + j ;
  int off = bvh->off[level] ;
  double *p00, *p10, *p11, *p01, *uv ;
  
  if ( ssi_bbox_ray_slab_test(&(bvh->xb[6*(off+idx)+0]),
			      &(bvh->xb[6*(off+idx)+3]),
			      orig, invr, rtmin, rtmax) == 0 ) {
    return 0 ;
  }

  /*slab hit, check for panel hit or child nodes*/
  if ( level == bvh->depth ) {
    /*check panel on leaf node*/
    p00 = &(bvh->x[3*((i+0)*(nb+1) + j + 0)]) ;
    p10 = &(bvh->x[3*((i+1)*(nb+1) + j + 0)]) ;
    p11 = &(bvh->x[3*((i+1)*(nb+1) + j + 1)]) ;
    p01 = &(bvh->x[3*((i+0)*(nb+1) + j + 1)]) ;
    uv = &(uvhits[uvstr*(*nhits)]) ;
    if ( bilinear_ray_patch_intersection(p00, p10, p11, p01, orig, r, uv) ) {
      if ( uv[2] >= rtmin && uv[2] <= rtmax ) {
	hits[(*nhits)] = idx ;
	(*nhits) ++ ;
	double x[3] ;
	bilinear_patch_srf_eval(p00, p10, p11, p01, uv[0], uv[1], x) ;
      }
    }

    return 0 ;
  }

  /*not a leaf node: check the children*/
  intersection_check(bvh, level+1, 2*nb, 2*i+0, 2*j+0, orig, r, invr,
		     rtmin, rtmax, hits, uvhits, uvstr, nhits) ;
  intersection_check(bvh, level+1, 2*nb, 2*i+1, 2*j+0, orig, r, invr,
		     rtmin, rtmax, hits, uvhits, uvstr, nhits) ;
  intersection_check(bvh, level+1, 2*nb, 2*i+1, 2*j+1, orig, r, invr,
		     rtmin, rtmax, hits, uvhits, uvstr, nhits) ;
  intersection_check(bvh, level+1, 2*nb, 2*i+0, 2*j+1, orig, r, invr,
		     rtmin, rtmax, hits, uvhits, uvstr, nhits) ;
  
  return 0 ;
}

/** 
 * Find intersection of ray segment with bilinear patch surface by
 * hierarchical tree traverse.
 * 
 * @param bvh ::ssi_bvh_t initialised with ::ssi_bvh_fill_grid and 
 * ::ssi_bvh_make_bboxes;
 * @param orig origin of ray;
 * @param r direction of ray (not necessarily normalised);
 * @param rtmin initial value of ray parameter on segment;
 * @param rtmax final value of ray parameter on segment;
 * @param uv on exit contains parameter values at intersection points;
 * @param uvstr stride in \a uv.
 * 
 * @return number of intersections found.
 */

int ssi_bvh_ray_intersection(ssi_bvh_t *bvh,
			     double *orig, double *r,
			     double rtmin, double rtmax,
			     double *uv, int uvstr)

{
  double invr[3], L00, L10, L11, L01, d, u, v ;
  int hits[128], i, nb, i0, j0, ni ;
  
  invr[0] = 1.0/r[0] ; invr[1] = 1.0/r[1] ; invr[2] = 1.0/r[2] ; 

  ni = 0 ;
  intersection_check(bvh, 0, 1, 0, 0, orig, r, invr, rtmin, rtmax,
		     hits, uv, uvstr, &ni) ;

  nb = 1 << bvh->depth ; d = 1.0/nb ;
  /*convert local coordinates to global*/
  for ( i = 0 ; i < ni ; i ++ ) {
    i0 = hits[i]/nb ; j0 = hits[i] % nb ;

    u = uv[i*uvstr+0] ; v = uv[i*uvstr+1] ;
    bilinear_shape_func(u, v, L00, L10, L11, L01) ;
    
    uv[i*uvstr+0] = d*((i0+0)*L00 + (i0+1)*L10 + (i0+1)*L11 + (i0+0)*L01) ;
    uv[i*uvstr+1] = d*((j0+0)*L00 + (j0+0)*L10 + (j0+1)*L11 + (j0+1)*L01) ;
  }
  
  return ni ;
}

int ssi_bvh_ray_intersection_slow(ssi_bvh_t *bvh,
				  double *orig, double *r,
				  double rtmin, double rtmax,
				  double *uv, int uvstr, int *ni)

{
  int nb, i, j ;
  double *p00, *p10, *p11, *p01 ;

  nb = 1 << bvh->depth ;

  for ( i = 0 ; i < nb ; i ++ ) {
    for ( j = 0 ; j < nb ; j ++ ) {
      p00 = &(bvh->x[3*((i+0)*(nb+1) + j + 0)]) ;
      p10 = &(bvh->x[3*((i+1)*(nb+1) + j + 0)]) ;
      p11 = &(bvh->x[3*((i+1)*(nb+1) + j + 1)]) ;
      p01 = &(bvh->x[3*((i+0)*(nb+1) + j + 1)]) ;
      bilinear_ray_patch_intersection(p00, p10, p11, p01, orig, r, uv) ;
    }
  }
  
  return 0 ;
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

static int ray_intersection(ssi_bvh_t *bvh1, ssi_bvh_t *bvh2,
			    int n,
			    int i0, int j0, int i1, int j1,
			    int fix, double *uvst)

/*
 * find intersection of a grid line on bvh2 with a surface patch on bvh1
 */
  
{
  double *x0, *x1, r[3], uv[32] ;
  
  x0 = &(bvh2->x[(i0*(n+1)+j0)*3]) ;
  x1 = &(bvh2->x[(i1*(n+1)+j1)*3]) ;
  ssi_vector_diff(r,x1,x0) ;

  if ( ssi_bvh_ray_intersection(bvh1, x0, r, 0, 1, uv, 3) ) {
    uvst[0] = uv[0] ;
    uvst[1] = uv[1] ;

    uvst[2] = (double)i0/n ;
    uvst[3] = (double)j0/n ;
    /* if ( fix == 3 ) uvst[2] += uv[2]*(i1 - i0) ; */
    /* if ( fix == 2 ) uvst[3] += uv[2]*(j1 - j0) ; */
    /* uvst[3] = d*j0 + uv[2]*(j1 - j0) ; */
    /* if ( uvst[3] <= 1.0 && uvst[3] >= 0.0 ) return 1 ; */
    return 1 ;
  }

  return 0 ;
}

static int find_intersection(ssi_bvh_t *bvh1, ssi_bvh_t *bvh2,
			     int n,
			     int i0, int j0, int i1, int j1,
			     double *uvst, double tol, int fix,
			     double *work)

{
  int idx ;
  if ( ray_intersection(bvh1, bvh2, n, i0, j0, i1, j1, fix, uvst) == 0 ) {
    return 0 ;
  }

  if ( refine_intersection(bvh1, bvh2, uvst, tol, n, fix, work) == 0 )  {
    if ( j0 == j1 )
      idx = j0*(n+1) + i0 ;
    else
      idx = i0*(n+1) + j0 + (n+1)*(n+1) ;
    uvst[4] = idx ;
    return 1 ;
  }

  return 0 ;
}

static int find_intersection_swap(ssi_bvh_t *bvh1, ssi_bvh_t *bvh2,
				  int n,
				  int i0, int j0, int i1, int j1,
				  double *uvst, double tol, int fix,
				  double *work)

{
  int idx ;
  
  if ( ray_intersection(bvh1, bvh2, n, i0, j0, i1, j1, fix, uvst) == 0 ) {
    return 0 ;
  }

  if ( refine_intersection(bvh1, bvh2, uvst, tol, n, fix, work) == 0 )  {
    swap_double_array(&(uvst[0]), &(uvst[2]), 2) ;
    if ( j0 == j1 )
      idx = j0*(n+1) + i0 ;
    else
      idx = i0*(n+1) + j0 + (n+1)*(n+1) ;
    uvst[4] = idx ;
    return 1 ;
  }

  return 0 ;
}

static int compare_points(const void *a, const void *b, void *data)

{
  const double *c1 = a, *c2 = b ;

  if ( c1[0] < c2[0] ) return -1 ;
  if ( c1[0] > c2[0] ) return  1 ;
  if ( c1[1] < c2[1] ) return -1 ;
  if ( c1[1] > c2[1] ) return  1 ;

  if ( c1[2] < c2[2] ) return -1 ;
  if ( c1[2] > c2[2] ) return  1 ;
  if ( c1[3] < c2[3] ) return -1 ;
  if ( c1[3] > c2[3] ) return  1 ;

  return 0 ;
}

/** 
 * Find points of intersection between two surfaces
 *
 * Points are output in \a c as list of surface parameters
 * \f$(u_{1},v_{1},u_{2},v_{2})\f$ with entry \f$i\f$ at \c c[i*cstr]. 
 * 
 * @param bvh1 initialised ::ss_bvh_t for first surface;
 * @param bvh2 initialised ::ss_bvh_t for second surface;
 * @param c on exit contains list of intersection points in surface 
 * parametric spaces;
 * @param cstr stride between intersection points in \a c (must be at least 
 * four); 
 * @param nc on exit, number of intersection points;
 * @param ncmax maximum number of intersection points (size of \a c);
 * @param tol tolerance for convergence of intersection points (square of 
 * distance between points as evaluated on the two surfaces);
 * @param tangent if not zero, estimate intersection curve tangent vector 
 * at each point;
 * @param work workspace, size at least 27 doubles.
 * 
 * @return 0 on success.
 */

int ssi_surface_surface_intersection_points(ssi_bvh_t *bvh1, ssi_bvh_t *bvh2,
					    double *c, int cstr, int *nc,
					    int ncmax,
					    double tol, int tangent,
					    double *work)

{
  int i, j, n ;
  double n1[3], n2[3], len, x[3], xu[3], xv[3], u, v ;
  
  if ( cstr < 4 ) {
    fprintf(stderr, "%s: cstr (%d) must be at least 4\n", __FUNCTION__, cstr) ;
    exit(1) ;
  }

  if ( tangent && cstr < 7 ) {
    fprintf(stderr,
	    "%s: cstr (%d) must be at least 7 if tangent is TRUE\n"
	    , __FUNCTION__, cstr) ;
    exit(1) ;
  }

#if 0
  n = (1 << bvh2->depth) ;

  for ( i = 1 ; i < n ; i ++ ) {
    for ( j = 1 ; j < n ; j ++ ) {
      (*nc) += find_intersection(bvh1, bvh2, n, i+0, j+0, i+0, j+1,
				 &(c[(*nc)*cstr]), tol, 2, work) ;
      (*nc) += find_intersection(bvh1, bvh2, n, i+0, j+0, i+1, j+0,
				 &(c[(*nc)*cstr]), tol, 3, work) ;
    }
  }

  for ( i = 0 ; i < n ; i ++ ) {
    for ( j = 0 ; j <= n ; j += n ) {
      (*nc) += find_intersection(bvh1, bvh2, n, j+0, i+0, j+0, i+1,
				 &(c[(*nc)*cstr]), tol, 2, work) ;
      (*nc) += find_intersection(bvh1, bvh2, n, i+0, j+0, i+1, j+0,
				 &(c[(*nc)*cstr]), tol, 3, work) ;
    }
  }

  return 0 ;
#endif
  
  n = (1 << bvh1->depth) ;

  for ( i = 1 ; i < n ; i ++ ) {
    for ( j = 1 ; j < n ; j ++ ) {
      (*nc) += find_intersection_swap(bvh2, bvh1, n, i+0, j+0, i+0, j+1,
				      &(c[(*nc)*cstr]), tol, 2, work) ;
      (*nc) += find_intersection_swap(bvh2, bvh1, n, i+0, j+0, i+1, j+0,
				      &(c[(*nc)*cstr]), tol, 3, work) ;
    }
  }

  for ( i = 0 ; i < n ; i ++ ) {
    for ( j = 0 ; j <= n ; j += n ) {
      (*nc) += find_intersection_swap(bvh2, bvh1, n, j+0, i+0, j+0, i+1,
				      &(c[(*nc)*cstr]), tol, 2, work) ;
      (*nc) += find_intersection_swap(bvh2, bvh1, n, i+0, j+0, i+1, j+0,
				      &(c[(*nc)*cstr]), tol, 3, work) ;
      (*nc) ++ ; (*nc)-- ;
      /* (*nc) += find_intersection_swap(bvh2, bvh1, n, j+0, i+0, j+0, i+1, */
      /* 				      &(c[(*nc)*cstr]), tol, 3, work) ; */
      /* (*nc) += find_intersection_swap(bvh2, bvh1, n, i+0, j+0, i+1, j+0, */
      /* 				      &(c[(*nc)*cstr]), tol, 2, work) ; */
    }
  }

  return 0 ;
  
  int nt = *nc ;
  for ( i = 0 ; i < nt ; i ++ ) {
    /*is point near boundary of bvh2?*/
    if ( 1.0 - c[i*cstr+2] < 0.05 ) {
      c[(*nc)*cstr+0] = c[i*cstr+0] ; 
      c[(*nc)*cstr+1] = c[i*cstr+1] ; 
      c[(*nc)*cstr+2] = 1.0 ; 
      c[(*nc)*cstr+3] = c[i*cstr+3] ; 
      if ( refine_intersection(bvh1, bvh2, &(c[(*nc)*cstr]), tol, n, 2, work)
	   == 0 ) {
	(*nc) ++ ;
      }
    }
    if ( c[i*cstr+2] < 0.05 ) {
      c[(*nc)*cstr+0] = c[i*cstr+0] ;
      c[(*nc)*cstr+1] = c[i*cstr+1] ;
      c[(*nc)*cstr+2] = 0.0 ;
      c[(*nc)*cstr+3] = c[i*cstr+3] ;
      /* c[i*cstr+2] = 0 ; */
      if ( refine_intersection(bvh1, bvh2, &(c[i*cstr]), tol, n, 2, work)
	   == 0 ) {
	(*nc) ++ ;
      }
    }
  }
  
  if ( tangent == 0 ) return 0 ;

  for ( i = 0 ; i < (*nc) ; i ++ ) {
    u = ssi_bvh_u_global(bvh1,c[i*cstr+0]) ;
    v = ssi_bvh_v_global(bvh1,c[i*cstr+1]) ;
    ssi_bvh_function(bvh1)(u, v, x, xu, xv, ssi_bvh_surface_data(bvh1)) ;
    ssi_vector_cross(n1, xu, xv) ;
    len = ssi_vector_length(n1) ;
    ssi_vector_scale(n1, 1.0/len) ;
    u = ssi_bvh_u_global(bvh2,c[i*cstr+2]) ;
    v = ssi_bvh_v_global(bvh2,c[i*cstr+3]) ;
    ssi_bvh_function(bvh2)(u, v, x, xu, xv, ssi_bvh_surface_data(bvh2)) ;
    ssi_vector_cross(n2, xu, xv) ;
    len = ssi_vector_length(n2) ;
    ssi_vector_scale(n2, 1.0/len) ;    
    ssi_vector_cross(&(c[i*cstr+4]), n1, n2) ;
  }
  
  return 0 ;
}

/** 
 * Sort intersection points found using
 * ::ssi_surface_surface_intersection and find duplicates
 *
 * Points are sorted by coordinates on first surface.
 * 
 * @param c list of intersection points from ::ssi_surface_surface_intersection;
 * @param cstr stride in \a c;
 * @param nc number of intersection points;
 * @param dup on exit, contains indices of points duplicated on first surface;
 * @param nd number of duplicate points.
 * 
 * @return 0 on success.
 */

int ssi_curve_sort_points(double *c, int cstr, int nc, int *dup, int *nd)

{
  int i, j ;

  *nd = 0 ;
  qsort_r(c, nc, cstr*sizeof(double), compare_points, NULL) ;

  /* return 0 ; */
  
  for ( i = 0 ; i < nc ; i ++ ) {
    for ( j = i + 1 ; j < nc - (*nd) ; j ++ ) {
      if ( ((c[i*cstr+0] == c[j*cstr+0]) &&
	    (c[i*cstr+1] == c[j*cstr+1]))
	   /* || */
	   /* ((c[i*cstr+2] == c[j*cstr+2]) && */
	   /*  (c[i*cstr+3] == c[j*cstr+3])) */
	   ) {
	/* swap_double_array(&(c[j*cstr]), &(c[(j+1)*cstr]), cstr) ; */
	/* swap_double_array(&(c[(j+1)*cstr]), &(c[(nc-(*nd)-1)*cstr]), cstr) ; */
	swap_double_array(&(c[j*cstr]), &(c[(nc-(*nd)-1)*cstr]), cstr) ;
	dup[2*(*nd)+0] = i ; dup[2*(*nd)+1] = nc-(*nd)-1 ;
	(*nd) ++ ;
      }
    }  
  }

  return 0 ;
}

/* static int point_is_duplicate(int *dup, int nd, int p, int *d) */

/* { */
/*   int i ; */
  
/*   for ( i = 0 ; i < nd ; i ++ ) { */
/*     if ( (dup[2*i+0] == p) || (dup[2*i+1] == p) ) { */
/*       *d = i ; return 1 ; */
/*     } */
/*   } */
  
/*   return 0 ; */
/* } */

/* static void closest_point(double *c, int cstr, int p, int dup[], */
/* 			  int *pc, int *pf) */

/* { */
/*   double di, dj ; */
/*   int i, j ; */

/*   i = dup[0] ; j = dup[1] ; */
/*   di = */
/*     (c[p*cstr+0] - c[i*cstr+0])*(c[p*cstr+0] - c[i*cstr+0]) +  */
/*     (c[p*cstr+1] - c[i*cstr+1])*(c[p*cstr+1] - c[i*cstr+1]) +  */
/*     (c[p*cstr+2] - c[i*cstr+2])*(c[p*cstr+2] - c[i*cstr+2]) +  */
/*     (c[p*cstr+3] - c[i*cstr+3])*(c[p*cstr+3] - c[i*cstr+3]) ; */
/*   dj = */
/*     (c[p*cstr+0] - c[j*cstr+0])*(c[p*cstr+0] - c[j*cstr+0]) +  */
/*     (c[p*cstr+1] - c[j*cstr+1])*(c[p*cstr+1] - c[j*cstr+1]) +  */
/*     (c[p*cstr+2] - c[j*cstr+2])*(c[p*cstr+2] - c[j*cstr+2]) +  */
/*     (c[p*cstr+3] - c[j*cstr+3])*(c[p*cstr+3] - c[j*cstr+3]) ; */

/*   if ( di < dj ) { */
/*     *pc = i ; *pf = j ; */
/*   } else { */
/*     *pc = j ; *pf = i ; */
/*   } */
  
/*   return ; */
/* } */

/* static void insert_point(int *p, int np, int idx, int pi) */

/* { */
/*   int i ; */

/*   for ( i = np ; i >= idx ; i -- ) p[i] = p[i-1] ; */

/*   p[idx] = pi ; */
  
/*   return ; */
/* } */

/* static void delete_point(int *p, int np, int idx) */

/* { */
/*   int i ; */

/*   for ( i = idx ; i < np ; i ++ ) p[i] = p[i+1] ; */
  
/*   return ; */
/* } */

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
  
  return ;
}

double ssi_bvh_u_global(ssi_bvh_t *bvh, double ul)

{
  double ug ;
  ssi_mapping_func_t mfunc ;

  mfunc = ssi_bvh_mapping_u(bvh) ;
  if ( mfunc == NULL ) {
    fprintf(stderr, "%s: no mapping defined\n", __FUNCTION__) ;
    exit(1) ;
  }

  /* if ( ul < 0 || ul > 1 ) { */
  /*   fprintf(stderr, "%s: ul (%lg) out of range (0,1)\n", __FUNCTION__, ul) ; */
  /*   exit(1) ; */
  /* } */

  ug = mfunc(ul, NULL, ssi_bvh_mapping_data_u(bvh)) ;

  return ug ;
}

double ssi_bvh_v_global(ssi_bvh_t *bvh, double vl)

{
  double vg ;
  ssi_mapping_func_t mfunc ;

  mfunc = ssi_bvh_mapping_v(bvh) ;
  if ( mfunc == NULL ) {
    fprintf(stderr, "%s: no mapping defined\n", __FUNCTION__) ;
    exit(1) ;
  }

  /* if ( vl < 0 || vl > 1 ) { */
  /*   fprintf(stderr, "%s: vl (%lg) out of range (0,1)\n", __FUNCTION__, vl) ; */
  /*   exit(1) ; */
  /* } */
  
  vg = mfunc(vl, NULL, ssi_bvh_mapping_data_v(bvh)) ;
  
  return vg ;
}

int ssi_point_is_boundary(double *v)

{
  if ( v[0] == 0 || v[0] == 1 || v[1] == 0 || v[1] == 1 ) return 1 ;
  if ( v[2] == 0 || v[2] == 1 || v[3] == 0 || v[3] == 1 ) return 2 ;
  
  return 0 ;
}

int ssi_curve_edge_check(ssi_bvh_t *bvh1, ssi_bvh_t *bvh2,
			 double *uv1, double *uv2,
			 double tol, double *uv, double *work)

{
  double uvi[4], d1, d2, d, C ; 
  int fix, r ;

  uv_midpoint(uv1, uv2, uvi, &fix) ;

  r = refine_intersection(bvh1, bvh2, uvi, tol, 1 << bvh2->depth, fix, work) ;

  d  = (uv1[0] - uv2[0])*(uv1[0] - uv2[0]) +
    (uv1[1] - uv2[1])*(uv1[1] - uv2[1]) ;
  d1 = (uv1[0] - uvi[0])*(uv1[0] - uvi[0]) +
    (uv1[1] - uvi[1])*(uv1[1] - uvi[1]) ;
  d2 = (uvi[0] - uv2[0])*(uvi[0] - uv2[0]) +
    (uvi[1] - uv2[1])*(uvi[1] - uv2[1]) ;

  if ( uv != NULL ) {
    uv[0] = uvi[0] ; uv[1] = uvi[1] ; uv[2] = uvi[2] ; uv[3] = uvi[3] ; 
  }

  d = sqrt(d) ; d1 = sqrt(d1) ; d2 = sqrt(d2) ;

  C = (d1*d1 + d2*d2 - d*d)/2.0/d1/d2 ;
  C = acos(C) ;

  if ( C <= 0.25*M_PI && d > 1e-9 ) return 1 ;
  
  /* if ( ABS(C) < cos(M_PI/4.0) && d > tol ) */
  /*   return 1 ; */
  
  /* if ( d < d1 + d2 && d > tol ) return 1 ; */
  
  /* d  = (uv1[2] - uv2[2])*(uv1[2] - uv2[2]) + */
  /*   (uv1[3] - uv2[3])*(uv1[3] - uv2[3]) ; */
  /* d1 = (uv1[2] - uvi[2])*(uv1[2] - uvi[2]) + */
  /*   (uv1[3] - uvi[3])*(uv1[3] - uvi[3]) ; */
  /* d2 = (uvi[2] - uv2[2])*(uvi[2] - uv2[2]) + */
  /*   (uvi[3] - uv2[3])*(uvi[3] - uv2[3]) ; */

  /* if ( d < d1 + d2 ) return 1 ; */

  return r ;
}

int ssi_curve_write_edges(FILE *f, int *e, int estr, int ne)

{
  int i ;

  for ( i = 0 ; i < ne ; i ++ ) {
    fprintf(f, "%d %d\n", e[i*estr+0], e[i*estr+1]) ;
  }
  
  return 0 ;
}

int ssi_bvh_point_eval(ssi_bvh_t *bvh, double u, double v,
		       double *x, double *xu, double *xv)

/*
 *  0 <= (u,v) <= 1
 */
  
{
  ssi_surface_func_t sfunc = bvh->sfunc ;
  double um, vm, du, dv ;
  ssi_mapping_func_t umfunc, vmfunc ;

  umfunc = ssi_bvh_mapping_u(bvh) ;
  vmfunc = ssi_bvh_mapping_v(bvh) ;

  um = umfunc(u, &du, ssi_bvh_mapping_data_u(bvh)) ;
  vm = vmfunc(v, &dv, ssi_bvh_mapping_data_v(bvh)) ;

  sfunc(um, vm, x, xu, xv, ssi_bvh_surface_data(bvh)) ;

  if ( xu == NULL ) return 0 ;

  xu[0] *= du ; xu[1] *= du ; xu[2] *= du ; 

  /* if ( xv == NULL ) return 0 ; */

  xv[0] *= dv ; xv[1] *= dv ; xv[2] *= dv ; 
  
  return 0 ;
}

int ssi_surface_fff(ssi_bvh_t *bvh, double u, double v,
		    double *E, double *F, double *G)

{
  double x[3], xu[3], xv[3] ;

  ssi_bvh_point_eval(bvh, u, v, x, xu, xv) ;

  *E = ssi_vector_scalar(xu, xu) ;
  *F = ssi_vector_scalar(xu, xv) ;
  *G = ssi_vector_scalar(xv, xv) ;
  
  return 0 ;
}

static int distance_func(ssi_bvh_t *bvh1, double u1, double v1,
			 ssi_bvh_t *bvh2, double u2, double v2,
			 int nc, 
			 double *d, double *dds, int fix)

{
  double x1[3], x1u[3], x1v[3], x2[3], x2u[3], x2v[3], dx[3], D[4], len ;
  int i ;
  
  ssi_bvh_point_eval(bvh1, u1, v1, x1, x1u, x1v) ;
  ssi_bvh_point_eval(bvh2, u2, v2, x2, x2u, x2v) ;

  ssi_vector_diff(dx,x1,x2) ;
  *d = ssi_vector_scalar(dx,dx) ;
  
  D[0] =  2.0*ssi_vector_scalar(x1u,dx) ;
  D[1] =  2.0*ssi_vector_scalar(x1v,dx) ;
  D[2] = -2.0*ssi_vector_scalar(x2u,dx) ;
  D[3] = -2.0*ssi_vector_scalar(x2v,dx) ;

  for ( i =       0 ; i < fix ; i ++ ) dds[i  ] = D[i] ;
  for ( i = fix + 1 ; i <   4 ; i ++ ) dds[i-1] = D[i] ;
  dds[nc] = 0 ;
  
  len = sqrt(dds[0]*dds[0]+dds[1]*dds[1]+dds[2]*dds[2]+dds[3]*dds[3]) ;

  for ( i = 0 ; i < nc ; i ++ ) dds[i] /= -len ;
  dds[nc] = 1.0 ;
  
  return 0 ;
}

int ssi_bvh_intersection_fix(ssi_bvh_t *bvh1, ssi_bvh_t *bvh2, double *uv,
			     int fix, double tol)

{
  void *data[8] ;
  int i, nc, s, ret ;
  double xf[5], *cfft, d, g[5], rwork[512], err, ds ;
  
  data[0] = bvh1 ;
  data[1] = bvh2 ;
  data[2] = &(uv[fix]) ;
  data[3] = &fix ;

  nc = ( fix < 4 ? 3 : 4 ) ;
  for ( i =       0 ; i < fix ; i ++ ) xf[i  ] = uv[i] ;
  for ( i = fix + 1 ; i <   4 ; i ++ ) xf[i-1] = uv[i] ;

  cfft = ssi_rks_butcher_tableau(&s) ;

  distance_func(bvh1, uv[0], uv[1], bvh2, uv[2], uv[3], nc, &d, g, fix) ;
  ds = 0.01 ;
  /* ret = ssi_rks_step(intersection_point_func, nc, g[4], ds, cfft, s, g, */
  /* 		     data, rwork, &err) ; */
  
  for ( i =       0 ; i < fix ; i ++ ) uv[i] = xf[i  ] ;
  for ( i = fix + 1 ; i <   4 ; i ++ ) uv[i] = xf[i-1] ;

  return 0 ;
}

static int compare_point_box_index(const void *a, const void *b, void *data)

{
  int nb = *((int *)data) ;
  int idx1, idx2 ;
  const double *c1 = a, *c2 = b ;

  idx1 = ssi_coordinate_box_index(c1,nb) ;
  idx2 = ssi_coordinate_box_index(c2,nb) ;
  
  if ( idx1 < idx2 ) return -1 ;
  if ( idx1 > idx2 ) return  1 ;

  return 0 ;
}

int ssi_points_sort_and_box(double *c, int cstr, int nc, int nb,
			    int *ib, int *ni)

{
  int idx, i ;
  
  qsort_r(c, nc, cstr*sizeof(double), compare_point_box_index, &nb) ;

  idx = ssi_coordinate_box_index(&(c[0*cstr]),nb) ;
  ib[2*0+0] = 0 ; ib[2*0+1] = idx ;
  
  *ni = 1 ;
  for ( i = 1 ; i < nc ; i ++ ) {
    if ( ssi_coordinate_box_index(&(c[i*cstr]),nb) != idx ) {
      idx = ssi_coordinate_box_index(&(c[i*cstr]),nb) ;
      ib[2*(*ni)+0] = i ; ib[2*(*ni)+1] = idx ;
      (*ni) ++ ;
    }
  }

  ib[2*(*ni)+0] = nc ; ib[2*(*ni)+1] = -1 ;
  
  return 0 ;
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

static void segment_point_distance(double *x1, double *x2, double *x,
				   double *t, double *r2)

{
  double r[4], r12[4], rt ;

  r[0] = x [0] - x1[0] ;
  r[1] = x [1] - x1[1] ; 
  r[2] = x [2] - x1[2] ;
  r[3] = x [3] - x1[3] ;

  r12[0] = x2[0] - x1[0] ;
  r12[1] = x2[1] - x1[1] ; 
  r12[2] = x2[2] - x1[2] ;
  r12[3] = x2[3] - x1[3] ;

  /* *t = (r[0]*r12[0] + r[1]*r12[1])/(r12[0]*r12[0] + r12[1]*r12[1]) ; */
  rt = r12[0]*r12[0] + r12[1]*r12[1] + r12[2]*r12[2] + r12[3]*r12[3] ;
  *t = (r[0]*r12[0] + r[1]*r12[1] +r[2]*r12[2] + r[3]*r12[3])/rt ;

  if ( (*t >= 0) && (*t <= 1.0) ) {
    r[0] = x1[0] + (*t)*r12[0] ; 
    r[1] = x1[1] + (*t)*r12[1] ;
    /* *r2 = */
    /*   (x[0] - r[0])*(x[0] - r[0]) + (x[1] - r[1])*(x[1] - r[1]) ; */
    r[2] = x1[2] + (*t)*r12[2] ;
    r[3] = x1[3] + (*t)*r12[3] ;
    *r2 =
      (x[0] - r[0])*(x[0] - r[0]) + (x[1] - r[1])*(x[1] - r[1]) +
      (x[2] - r[2])*(x[2] - r[2]) + (x[3] - r[3])*(x[3] - r[3]) ;
    return ;
  }

  /*find which endpoint is nearest*/
  /* r12[0] = (x[0] - x1[0])*(x[0] - x1[0]) + (x[1] - x1[1])*(x[1] - x1[1]) ; */
  /* r12[1] = (x[0] - x2[0])*(x[0] - x2[0]) + (x[1] - x2[1])*(x[1] - x2[1]) ; */

  r12[0] = distance4(x, x1) ;
  r12[1] = distance4(x, x2) ;
  
  if ( r12[0] < r12[1] ) {
    *t = 0.0 ; *r2 = r12[0] ;
    return ;
  }
  
  *t = 1.0 ; *r2 = r12[1] ;

  return ;
}

int ssi_curve_nearest_segment(double *c, int cstr,
			      int *seg, int sstr, int nseg,
			      double *x,
			      int *smin, double *tmin, double *r2min)

{
  int i, p1, p2 ;
  double r2, t ;
  
  *r2min = DBL_MAX ;

  for ( i = 0 ; i < nseg ; i ++ ) {
    p1 = seg[sstr*i+0] ; p2 = seg[sstr*i+1] ;
    segment_point_distance(&(c[p1*cstr]), &(c[p2*cstr]), x, &t, &r2) ;
    if ( r2 < *r2min ) {
      *smin = i ; *tmin = t ; *r2min = r2 ;
    }
  }
  
  return 0 ;
}

/**
 *
 * @}
 *
 */
