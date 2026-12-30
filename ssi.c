#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include <float.h>

#include "bilinear.h"
#include "praxis.h"

#include "ssi.h"

/*debugging macros: define to switch on tracing of actions as required*/

/*when finding intersection points using
  ssi_surface_surface_intersection_points, output the midpoint of each
  edge checked to stdout and exit at the end of the function*/
/* #define SSI_DEBUG_EDGE_CHECK */

typedef int (* ssi_rks_func_t)(double t, double *f, double *df,
				int n, void *data) ;

int ssi_rks_step(ssi_rks_func_t func, int n, double t, double h,
		  double *cfft, int s, double *f, void *data,
		 double *work, double *err) ;
double *ssi_rks_butcher_tableau(int *s) ;

/**
 * @ingroup functions
 *
 * @{
 * 
 */

static void swap_int(int *a, int *b, int n)

{
  int i, tmp ;

  for ( i = 0 ; i < n ; i ++ ) {
    tmp = a[i] ; a[i] = b[i] ; b[i] = tmp ;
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

/** 
 * Linear mapping of coordinate, \f$u'=u_{\min}+(u_{\max}-u_{\min})u\f$
 * 
 * @param u input parameter \f$0\leq u \leq 1\f$;
 * @param du if not NULL, contains derivative \f$\partial u'/\partial u\f$ 
 * of mapping on exit;
 * @param data pointer to double array of \f$[u_{\min}, u_{\max}]\f$
 * 
 * @return mapped coordinate \f$u'\f$.
 */

double ssi_mapping_linear(double u, double *du, void *data)

{
  double *ulim = data ;
  double um ;
  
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
 * @param du if not NULL, contains derivative \f$\partial u'/\partial u\f$ 
 * of mapping on exit;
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
 * @param du if not NULL, contains derivative \f$\partial u'/\partial u\f$ 
 * of mapping on exit;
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

  ssi_bvh_depth(b) = depth ;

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
  
  n = 1 << ssi_bvh_depth(bvh) ;
  for ( i = 0 ; i <= n ; i ++ ) {
    u = umfunc((double)i/n, NULL, umdata) ;
    for ( j = 0 ; j <= n ; j ++ ) {
      v = vmfunc((double)j/n, NULL, vmdata) ;
      if ( (ret = sfunc(u, v, &(bvh->x[(i*(n+1)+j)*3]), NULL, NULL, data)) ) {
	return ret ;
      }
    }
  }
  
  ssi_bvh_function(bvh) = sfunc ;
  ssi_bvh_surface_data(bvh) = data ;
  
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

  n = 1 << ssi_bvh_depth(bvh) ;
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
 * Write a surface grid to file. The grid may be part of the whole
 * surface.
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
  if ( level == ssi_bvh_depth(bvh) ) {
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
 * @param rtmax maximum value of ray parameter for intersection.
 * 
 * @return 0 if no intersection, 1 otherwise.
 */

int ssi_bbox_ray_slab_test(double *p0, double *p1,
			   double *orig, double *invr,
			   double rtmin, double rtmax)

{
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
  double *p00, *p10, *p11, *p01, *uv, x[3] ;
  
  if ( ssi_bbox_ray_slab_test(&(bvh->xb[6*(off+idx)+0]),
			      &(bvh->xb[6*(off+idx)+3]),
			      orig, invr, rtmin, rtmax) == 0 ) {
    return 0 ;
  }

  /*slab hit, check for panel hit or child nodes*/
  if ( level == ssi_bvh_depth(bvh) ) {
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

  nb = 1 << ssi_bvh_depth(bvh) ; d = 1.0/nb ;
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

  nb = 1 << ssi_bvh_depth(bvh) ;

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
			       int n, double tol, int fix,
			       double *uvst, double *work)

/*
 * refine estimated intersection of a grid line on bvh1 with bvh2
 *
 * input:
 *
 * bvh1, bvh2: hierarchical bounding trees with initialised bilinear
 *             patches;
 *          n: number of grid points per edge on bvh1;
 *        tol: praxis solver tolerance for refinement;
 *        fix: coordinate to hold fixed in refining intersection, if fix > 3
 *             all coordinates are free;      
 * output:
 *
 *       uvst: on exit contains intersection point if found to
 *             tolerance tol;
 *
 * return 1 if intersection found to tolerance, 0 otherwise
 */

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

  /*failed to converge*/
  if ( r > tol ) return 0 ;

  for ( i =       0 ; i < fix ; i ++ ) uvst[i] = x[i  ] ;
  for ( i = fix + 1 ; i <   4 ; i ++ ) uvst[i] = x[i-1] ;

  /*solution out of range*/
  if ( uvst[0] < 0 || uvst[0] > 1 ) return 0 ;
  if ( uvst[1] < 0 || uvst[1] > 1 ) return 0 ;
  if ( uvst[2] < 0 || uvst[2] > 1 ) return 0 ;
  if ( uvst[3] < 0 || uvst[3] > 1 ) return 0 ;
  
  return 1 ;
}

static int ray_intersection(ssi_bvh_t *bvh1, ssi_bvh_t *bvh2,
			    int n,
			    int i0, int j0, int i1, int j1,
			    double *uvst)

/*
 * find intersection of a grid line on bvh1 with a surface patch on bvh2
 *
 * input:
 *
 * bvh1, bvh2: hierarchical bounding trees with initialised bilinear
 *             patches;
 *          n: number of grid points per edge on bvh1;
 *    (i0,j0): index of grid point at start of intersecting ray;
 *    (i1,j1): index of grid point at end of intersecting ray;
 *
 * output:
 *
 *       uvst: on exit contains estimated intersection point
 *             (u1,v1,u2,v2); (u1,v1) will lie on a grid line of bvh1,
 *             i.e. u1 or v1 will be equal to an integer multiple of 1/n;
 *
 * return 1 if intersection found, 0 otherwise
 */
  
{
  double *x0, *x1, r[3], uv[6] ;

  x0 = &(bvh1->x[(i0*(n+1)+j0)*3]) ;
  x1 = &(bvh1->x[(i1*(n+1)+j1)*3]) ;
  ssi_vector_diff(r,x1,x0) ;

#ifdef SSI_DEBUG_EDGE_CHECK
  fprintf(stdout, "%lg %lg\n", (double)(i0+i1)*0.5, (double)(j0+j1)*0.5) ;
#endif /*SSI_DEBUG_EDGE_CHECK*/
  
  if ( ssi_bvh_ray_intersection(bvh2, x0, r, 0, 1, uv, 3) ) {
    uvst[2] = uv[0] ;
    uvst[3] = uv[1] ;

    uvst[0] = (double)i0/n ;
    uvst[1] = (double)j0/n ;

    return 1 ;
  }

  return 0 ;
}

static int find_intersection(ssi_bvh_t *bvh1, ssi_bvh_t *bvh2,
			     int n,
			     int i0, int j0, int i1, int j1,
			     double tol, int fix, double *uvst,
			     double *work)

/*
 * find the intersection of a segment on surface bvh1 with surface
 * bvh2
 *
 * input:
 *
 * bvh1, bvh2: hierarchical bounding trees with initialised bilinear
 *             patches;
 *          n: number of grid points per edge on bvh1;
 *    (i0,j0): index of grid point at start of intersecting ray;
 *    (i1,j1): index of grid point at end of intersecting ray;
 *
 *        tol: praxis solver tolerance for refinement;
 *        fix: coordinate to hold fixed in refining intersection, if fix > 3
 *             all coordinates are free;      
 *       work: workspace for praxis solver (6*n + n*n elements, n = 3 or 4);
 *
 * output:
 *
 *       uvst: on exit contains estimated intersection point
 *             (u1,v1,u2,v2); (u1,v1) will lie on a grid line of bvh1,
 *             i.e. u1 or v1 will be equal to an integer multiple of 1/n;
 *
 * return 0 if no intersection found to tolerance tol, 1 otherwise.
 */
  
{
  if ( ray_intersection(bvh1, bvh2, n, i0, j0, i1, j1, uvst) == 0 ) {
    return 0 ;
  }

  return refine_intersection(bvh1, bvh2, n, tol, fix, uvst, work) ;
}

/** 
 * Find point in a list (mainly for finding duplicate points)
 * 
 * @param p list of points;
 * @param pstr data stride in \a p (much be at least four);
 * @param np number of points in \a p;
 * @param x point to be found in \a p.
 * 
 * @return index of point in \a p for which all four coordinates match
 * \a x, -1 if no duplicate is found.
 */

int ssi_point_in_list(double *p, int pstr, int np, double *x)

{
  int i ;

  for ( i = 0 ; i < np ; i ++ ) {
    if ( ( p[i*pstr+0] == x[0] ) &&
	 ( p[i*pstr+1] == x[1] ) &&
	 ( p[i*pstr+2] == x[2] ) &&
	 ( p[i*pstr+3] == x[3] ) ) return i ;
  }
  
  return -1 ;
}

/** 
 * Find points of intersection between two surfaces
 *
 * Points are output in \a c as list of surface parameters
 * \f$(u_{1},v_{1},u_{2},v_{2})\f$ with entry \f$i\f$ at \c
 * c[i*cstr]. Coordinates \f$(u_{1},v_{1})\f$ lie on grid lines of
 * surface 1, i.e. \f$u_{1}=i/n\f$ or \f$v_{1}=j/n\f$ where
 * \f$n=2^{d}\f$ where \f$d\f$ is refinement depth of \a bvh1.
 * 
 * @param bvh1 initialised ::ssi_bvh_t for first surface;
 * @param bvh2 initialised ::ssi_bvh_t for second surface;
 * @param c on exit contains list of intersection points in surface 
 * parametric spaces;
 * @param cstr stride between intersection points in \a c (must be at least 
 * four); 
 * @param nc on exit, number of intersection points;
 * @param ncmax maximum number of intersection points (size of \a c);
 * @param tol tolerance for convergence of intersection points (square of 
 * distance between points as evaluated on the two surfaces);
 * @param work workspace, size at least 27 doubles.
 * 
 * @return 0 on success, 1 if *nc >= ncmax.
 */

int ssi_surface_surface_intersection_points(ssi_bvh_t *bvh1, ssi_bvh_t *bvh2,
					    double *c, int cstr, int *nc,
					    int ncmax, double tol,
					    double *work)

{
  int i, j, n ;
  
  if ( cstr < 4 ) {
    fprintf(stderr, "%s: cstr (%d) must be at least 4\n", __FUNCTION__, cstr) ;
    exit(1) ;
  }

  n = (1 << ssi_bvh_depth(bvh1)) ;

  for ( j = 0 ; j < n ; j ++ ) {
    for ( i = 0 ; i < n ; i ++ ) {
      (*nc) += ( find_intersection(bvh1, bvh2, n, i+0, j+0, i+0, j+1,
				   tol, 0, &(c[(*nc)*cstr]), work) &&
		 (ssi_point_in_list(c, cstr, (*nc), &(c[(*nc)*cstr])) == -1) ) ;
      if ( (*nc) >= ncmax ) return 1 ;
      (*nc) += ( find_intersection(bvh1, bvh2, n, i+0, j+0, i+1, j+0,
				   tol, 1, &(c[(*nc)*cstr]), work) &&
		 (ssi_point_in_list(c, cstr, (*nc), &(c[(*nc)*cstr])) == -1) ) ;
      if ( (*nc) >= ncmax ) return 1 ;
    }
    (*nc) += ( find_intersection(bvh1, bvh2, n, i+0, j+0, i+0, j+1,
				 tol, 0, &(c[(*nc)*cstr]), work) &&
	       (ssi_point_in_list(c, cstr, (*nc), &(c[(*nc)*cstr])) == -1) ) ;
    if ( (*nc) >= ncmax ) return 1 ;
    (*nc) += ( find_intersection(bvh1, bvh2, n, j+0, i+0, j+1, i+0,
				 tol, 1, &(c[(*nc)*cstr]), work) &&
	       (ssi_point_in_list(c, cstr, (*nc), &(c[(*nc)*cstr])) == -1) ) ;
    if ( (*nc) >= ncmax ) return 1 ;
  }

#ifdef SSI_DEBUG_EDGE_CHECK
  exit(0) ;
#endif /*SSI_DEBUG_EDGE_CHECK*/
  
  return 0 ;
}

/** 
 * Find \f$u\f$ in global parameter space from local coordinate
 * \f$0\leq u\leq 1\f$. 
 * 
 * @param bvh ::ssi_bvh_t;
 * @param ul local coordinate on \a bvh \f$0\leq u\leq 1\f$.
 * 
 * @return coordinate on parametric surface mapped using appropriate
 * ::ssi_mapping_func_t on \a bvh.
 */

double ssi_bvh_u_global(ssi_bvh_t *bvh, double ul)

{
  double ug ;
  ssi_mapping_func_t mfunc ;

  mfunc = ssi_bvh_mapping_u(bvh) ;
  if ( mfunc == NULL ) {
    fprintf(stderr, "%s: no mapping defined\n", __FUNCTION__) ;
    exit(1) ;
  }

  ug = mfunc(ul, NULL, ssi_bvh_mapping_data_u(bvh)) ;

  return ug ;
}

/** 
 * Find \f$v\f$ in global parameter space from local coordinate
 * \f$0\leq v\leq 1\f$. 
 * 
 * @param bvh ::ssi_bvh_t;
 * @param vl local coordinate on \a bvh \f$0\leq v\leq 1\f$.
 * 
 * @return coordinate on parametric surface mapped using appropriate
 * ::ssi_mapping_func_t on \a bvh.
 */

double ssi_bvh_v_global(ssi_bvh_t *bvh, double vl)

{
  double vg ;
  ssi_mapping_func_t mfunc ;

  mfunc = ssi_bvh_mapping_v(bvh) ;
  if ( mfunc == NULL ) {
    fprintf(stderr, "%s: no mapping defined\n", __FUNCTION__) ;
    exit(1) ;
  }
  
  vg = mfunc(vl, NULL, ssi_bvh_mapping_data_v(bvh)) ;
  
  return vg ;
}

/** 
 * Check if point is boundary
 * 
 * @param v four-vector of coordinates on two parametric surface.
 * 
 * @return 1 if \a v lies on a boundary of first surface, 2 if on
 * boundary of second surface, 0 otherwise.
 */

int ssi_point_is_boundary(double *v)

{
  if ( v[0] == 0 || v[0] == 1 || v[1] == 0 || v[1] == 1 ) return 1 ;
  if ( v[2] == 0 || v[2] == 1 || v[3] == 0 || v[3] == 1 ) return 2 ;
  
  return 0 ;
}

/** 
 * Write a list of segments to file, two indices per line.
 * 
 * @param f ouput file stream;
 * @param s list of segments;
 * @param sstr data stride in \a s;
 * @param ns number of segments in \a s.
 * 
 * @return 0 on success.
 */

int ssi_curve_write_segments(FILE *f, int *s, int sstr, int ns)

{
  int i ;

  for ( i = 0 ; i < ns ; i ++ ) {
    fprintf(f, "%d %d\n", s[i*sstr+0], s[i*sstr+1]) ;
  }
  
  return 0 ;
}

/** 
 * Evaluate a point on a surface contained in a Bounding Volume
 * Hierarchy. Coordinates \f$(u,v)\f$ are mapped from
 * \f$[0,1]\times[0,1]\f$ before evaluation using ::ssi_bvh_mapping_u
 * and ::ssi_bvh_mapping_v.
 * 
 * @param bvh ::ssi_bvh_t to be evaluated; 
 * @param u BVH coordinate, \f$0\leq u \leq 1\f$;
 * @param v BVH coordinate, \f$0\leq v \leq 1\f$;
 * @param x point on surface \f$\mathbf{x}(u,v)\f$;
 * @param xu if not NULL, \f$\partial \mathbf{x}/\partial u\f$;
 * @param xv if not NULL, \f$\partial \mathbf{x}/\partial v\f$.
 * 
 * @return 0 on success.
 */

int ssi_bvh_point_eval(ssi_bvh_t *bvh, double u, double v,
		       double *x, double *xu, double *xv)

{
  ssi_surface_func_t sfunc = ssi_bvh_function(bvh) ;
  double um, vm, du, dv ;
  ssi_mapping_func_t umfunc, vmfunc ;

  umfunc = ssi_bvh_mapping_u(bvh) ;
  vmfunc = ssi_bvh_mapping_v(bvh) ;

  um = umfunc(u, &du, ssi_bvh_mapping_data_u(bvh)) ;
  vm = vmfunc(v, &dv, ssi_bvh_mapping_data_v(bvh)) ;

  sfunc(um, vm, x, xu, xv, ssi_bvh_surface_data(bvh)) ;

  if ( xu == NULL ) return 0 ;

  xu[0] *= du ; xu[1] *= du ; xu[2] *= du ; 

  if ( xv == NULL ) return 0 ;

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

  rt = r12[0]*r12[0] + r12[1]*r12[1] + r12[2]*r12[2] + r12[3]*r12[3] ;
  *t = (r[0]*r12[0] + r[1]*r12[1] +r[2]*r12[2] + r[3]*r12[3])/rt ;

  if ( (*t >= 0) && (*t <= 1.0) ) {
    r[0] = x1[0] + (*t)*r12[0] ; 
    r[1] = x1[1] + (*t)*r12[1] ;
    r[2] = x1[2] + (*t)*r12[2] ;
    r[3] = x1[3] + (*t)*r12[3] ;
    *r2 =
      (x[0] - r[0])*(x[0] - r[0]) + (x[1] - r[1])*(x[1] - r[1]) +
      (x[2] - r[2])*(x[2] - r[2]) + (x[3] - r[3])*(x[3] - r[3]) ;
    return ;
  }

  /*find which endpoint is nearest*/
  r12[0] = distance4(x, x1) ;
  r12[1] = distance4(x, x2) ;
  
  if ( r12[0] < r12[1] ) {
    *t = 0.0 ; *r2 = r12[0] ;
    return ;
  }
  
  *t = 1.0 ; *r2 = r12[1] ;

  return ;
}

/** 
 * Find the segment on a curve closest to a given point.
 * 
 * @param c list of points on curve;
 * @param cstr data stride in \a c;
 * @param seg list of segments on curve;
 * @param sstr data stride in \a seg;
 * @param nseg number of segments;
 * @param x four-coordinate point;
 * @param smin on exit index of closest segment;
 * @param tmin on exit coordinate of closest point on segment 
 * (\f$0\leq t \leq 1\f$); 
 * @param r2min on exit square of distance to closest point on segment. 
 * 
 * @return 0 on success.
 */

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

  /* if ( (*nbox) > 2 ) fprintf(stderr, "*\n") ; */
  
  return ;
}

/** 
 * Join points with segments to generate connected curve
 * 
 * @param p list of points;
 * @param pstr data stride in \a p;
 * @param np number of points in \a p;
 * @param nb number of boxes on grid to check;
 * @param l2max square of maximum permitted segment length;
 * @param seg on exit list of segments;
 * @param sstr data strides in \a seg;
 * @param nsegmax maximum number of segments in \a seg;
 * @param nseg on exit number of segments.
 * 
 * @return 0 on success, 1 if nseg >= nsegmax.
 */

int ssi_points_segments(double *p, int pstr, int np, int nb, double l2max, 
			int *seg, int sstr, int nsegmax, int *nseg)

{
  int i, j, k, l, boxes[64], nbox ;
  
  for ( i = 0 ; i < nb ; i ++ ) {
    for ( j = 0 ; j < nb ; j ++ ) {
      points_in_box(p, pstr, np, nb, i, j, boxes, &nbox) ;
      for ( k = 0 ; k < nbox ; k ++ ) {
	for ( l = k + 1 ; l < nbox ; l ++ ) {
	  /*ignore spuriously long segments*/
	  if ( distance4(&(p[boxes[k]*pstr]), &(p[boxes[l]*pstr])) < l2max ) {
	    seg[sstr*(*nseg)+0] = MIN(boxes[k], boxes[l]) ;
	    seg[sstr*(*nseg)+1] = MAX(boxes[k], boxes[l]) ;
	    (*nseg) ++ ;
	    if ( (*nseg) >= nsegmax ) return 1 ;
	  }
	}
      }
    }
  }

  return 0 ;
}

int ssi_segments_add_point(double *p, int pstr,
			   int *seg, int sstr, int nsegmax, int *nseg,
			   double *x, int ix)

{
  int smin, i, j ;
  double tmin, r2min ;

  if ( *nseg >= nsegmax ) return 1 ;
  
  ssi_curve_nearest_segment(p, pstr, seg, sstr, *nseg, x, &smin,
			    &tmin, &r2min) ;

  if ( (tmin > 0.0) && (tmin < 1.0) ) {
    /*insert point and split segment*/
    i = seg[sstr*smin+0] ; j = seg[sstr*smin+1] ;
    seg[sstr*  smin +0] = MIN(i,ix) ; seg[sstr*  smin +1] = MAX(i,ix) ;
    seg[sstr*(*nseg)+0] = MIN(j,ix) ; seg[sstr*(*nseg)+1] = MAX(j,ix) ;
    (*nseg) ++ ;
  } else {
    if ( tmin == 0 ) {
      seg[sstr*(*nseg)+0] = MIN(ix,seg[sstr*smin+0]) ;
      seg[sstr*(*nseg)+1] = MAX(ix,seg[sstr*smin+0]) ;
    } else {
      seg[sstr*(*nseg)+0] = MIN(ix,seg[sstr*smin+1]) ;
      seg[sstr*(*nseg)+1] = MAX(ix,seg[sstr*smin+1]) ;
    }
    (*nseg) ++ ;
  }

  return 0 ;
}

/** 
 * Find intersection curve of two surfaces.
 * 
 * @param bvh1 an initialised ::ssi_bvh_t;
 * @param bvh2 an initialised ::ssi_bvh_t;
 * @param c on exit contains points on intersection curve;
 * @param cstr data stride in \a c (must be at least 4);
 * @param ncmax maximum number of points in \a c;
 * @param nc on exit, number of points in \a c; 
 * @param tol convergence tolerance for intersection;
 * @param seg list of segments on intersection curve(s);
 * @param sstr data stride in \a s (must be at least 2);
 * @param nsegmax maximum number of segments in \a seg;
 * @param nseg on exit, number of segments in \a seg;
 * @param work workspace, at least 27 elements.
 * 
 * @return 0 on success, 1 if maximum number of points is reached, 2
 * if maximum number of segments is reached.
 */

int ssi_surface_intersection(ssi_bvh_t *bvh1, ssi_bvh_t *bvh2,
			     double *c, int cstr, int ncmax, int *nc,
			     double tol,
			     int *seg, int sstr, int nsegmax, int *nseg,
			     double *work)

{
  int nd, nb, i, r ;

  (*nc) = 0 ;
  r = ssi_surface_surface_intersection_points(bvh1, bvh2, c, cstr, nc, ncmax,
					     tol, work) ;
  if ( r != 0 ) return 1 ;
  nd = (*nc) ;
  r = ssi_surface_surface_intersection_points(bvh2, bvh1, c, cstr, nc, ncmax,
					      tol, work) ;
  if ( r != 0 ) return 1 ;

  /*coordinates in second part of list of intersection points are
    swapped*/
  for ( i = nd ; i < (*nc) ; i ++ ) {
    swap_double_array(&(c[cstr*i+0]), &(c[cstr*i+2]), 2) ;
  }
  
  *nseg = 0 ; nb = 1 << ssi_bvh_depth(bvh1) ;
  r = ssi_points_segments(c, cstr, nd, nb, 2.0/nb,
			  seg, sstr, nsegmax, nseg) ;

  if ( r != 0 ) return 2 ;

  for ( i = nd ; i < (*nc) ; i ++ ) {
    if ( ssi_segments_add_point(c, cstr, seg, sstr, nsegmax, nseg,
				&(c[i*cstr]), i) != 0 ) return 2 ;
  }
  
  return 0 ;
}

/** 
 * Find free ends of a list of segments. A free end is node with only
 * one segment connected to it.
 * 
 * @param np number of points in list;
 * @param s list of segments;
 * @param sstr data stride in \a s;
 * @param ns number of segments in \a s;
 * @param f on exit contains list of nodes which appear on only one 
 * segment in \a s;
 * @param nf on exit, number of entries in \a f.
 * 
 * @return 0 on success.
 */

int ssi_path_free_ends(int np, int *s, int sstr, int ns, int *f, int *nf)

{
  int i, j, n ;

  *nf = 0 ;
  for ( i = 0 ; i < np ; i ++ ) {
    n = 0 ;
    for ( j = 0 ; j < ns ; j ++ ) {
      if ( (s[sstr*j+0] == i) || (s[sstr*j+1] == i) ) n ++ ;
    }
    if ( n == 1 ) {
      f[(*nf)] = i ;
      (*nf) ++ ;
    }
  }

  return 0 ;
}

/** 
 * Write an intersection path (or any other path) to output in a
 * general format.
 *
 * For example, to write a path to an Asymptote file:
 *
 * \verbatim
ssi_bvh_path_fprintf(output, bvh1, c, cstr, seg, sstr, nseg, "p = ", "(%lg,%lg,%lg)", "--(%lg,%lg,%lg)", "--(%lg,%lg,%lg) ;\n") ;
 \endverbatim
 * 
 * Points are evaluated on the BVH surface supplied using coordinates
 * in the point list \a p. Points evaluated are given by the first
 * index in each segment in the list \a seg, followed by the last
 * point in the final segment in the list.
 * 
 * @param f output FILE;
 * @param bvh ::ssi_bvh_t whose surface is to be evaluated;
 * @param p points on \a bvh in \f$(u,v\f$) parametric space;
 * @param pstr data stride in \a p;
 * @param seg ordered list of segments on path; 
 * @param sstr data stride in seg;
 * @param nseg number of segments; 
 * @param init initialisation string to write to output;
 * @param first format string to write first point;
 * @param path format string to write intermediate points;
 * @param last format string to write last point on path.
 * 
 * @return 0 on success.
 */

int ssi_bvh_path_fprintf(FILE *f, ssi_bvh_t *bvh, double *p, int pstr,
			 int *seg, int sstr, int nseg,
			 char *init, char *first, char *path, char *last)

{
  int i ;
  double x[3] ;
  
  fprintf(f, init) ;

  i = 0 ;
  ssi_bvh_point_eval(bvh, p[seg[i*sstr+0]*pstr+0], p[seg[i*sstr+0]*pstr+1], x,
		     NULL, NULL) ;
  fprintf(f, first, x[0], x[1], x[2]) ;
  for ( i = 1 ; i < nseg ; i ++ ) {
    ssi_bvh_point_eval(bvh, p[seg[i*sstr+0]*pstr+0], p[seg[i*sstr+0]*pstr+1], x,
		       NULL, NULL) ;
    fprintf(f, path, x[0], x[1], x[2]) ;
  }
  i = nseg - 1 ;
  ssi_bvh_point_eval(bvh, p[seg[i*sstr+1]*pstr+0], p[seg[i*sstr+1]*pstr+1], x,
		     NULL, NULL) ;
  fprintf(f, last, x[0], x[1], x[2]) ;
  
  return 0 ;
}

static int segments_connected(int *s1, int *s2)

{
  if ( s1[0] == s2[0] ||
       s1[0] == s2[1] ||
       s1[1] == s2[0] ||
       s1[1] == s2[1] ) return 1 ;
  
  return 0 ;
}

static int point_in_segment(int *seg, int sstr, int nseg, int p)

{
  int i ;

  for ( i = 0 ; i < nseg ; i ++ ) {
    if ( (seg[sstr*i+0] == p) || (seg[sstr*i+1] == p) ) return i ;
  }
  
  return -1 ;
}

static int order_segments(int *seg, int sstr, int nseg, int *ef, int *nfree)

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

/** 
 * Order segments in a list into intersection (sub)paths
 * 
 * @param seg list of segments on intersection path(s);
 * @param sstr data stride in \a seg;
 * @param nseg number of entries in \a seg;
 * @param ef indices of points which are free ends;
 * @param nfree number of free ends in \a ef;
 * @param paths on exit indices of start points of connected (sub)paths in 
 * \a seg, which is reordered into connected lists;
 * @param npth number of paths in \a paths.
 * 
 * @return 0 on success.
 */

int ssi_path_order_segments(int *seg, int sstr, int nseg,
			    int *ef, int *nfree, int *paths, int *npth)

{
  int ns ;

  paths[0] = 0 ;
  *npth = 0 ;

  ns = 1 ;
  while ( ns != 0 ) {
    ns = order_segments(&(seg[paths[(*npth)]*sstr]), sstr,
			nseg-paths[(*npth)], ef, nfree) ;
    paths[(*npth)+1] = paths[(*npth)] + ns ;
    (*npth) ++ ;
  }
  (*npth) -- ;
  
  return 0 ;
}

/**
 *
 * @}
 *
 */
