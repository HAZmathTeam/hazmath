/*! \file src/fem/interp.c
 *
 *  \brief This code contains functions for interpolating FE approximations
 *         and their derivatives using FE basis functions, as well as routines
 *         for evaluating expressions on the FE spaces (projections)
 *
 *  Created by James Adler, Xiaozhe Hu, and Ludmil Zikatanov on 2/1/15.
 *  Copyright 2016__HAZMATH__. All rights reserved.
 *
 *  \note modified by Casey Cavanaugh 04/18/2019
 *  \note modified by James Adler     04/19/2019
 *  \note Updated on 11/3/2018 for 0-1 fix.
 *  \note Updated on 03/31/2021 for efficiency
 *
 */

#include "hazmath.h"

/********************************************************************/
/**************** Interpolation Routines ****************************/
/********************************************************************/
/*!
 * \fn void fe_interpolation_to_x(REAL* val,REAL* u,REAL* x,fe_local_data*
 * fe_data,simplex_local_data* elm_data,INT space_index)
 *
 * \brief Interpolate a finite-element approximation to any other point in the
 *        given element using the given type of elements.
 *
 * \note We assume u is given and properly ordered on the given element
 *
 * \param u           Values of FEM approximation at DoF of space on element
 * only
 * \param x           Coordinates where to compute value
 * \param fe_data     Local FE space data
 * \param elm_data    Local Mesh Data
 * \param space_index Index of fe space inside fe system
 *
 * \return val        Pointer to value of approximation at given x
 *
 */
void fe_interpolation_to_x(REAL* val, REAL* u, REAL* x, fe_local_data* fe_data,
                           simplex_local_data* elm_data, INT space_index) {
  INT i, j;

  // Get FE and Mesh data
  INT dof_per_elm = fe_data->n_dof_per_space[space_index];
  INT scal_or_vec = fe_data->scal_or_vec[space_index];
  INT dim = elm_data->dim;

  // Spot to store data
  REAL coef[dim];

  // Grab basis functions on element at point x
  get_FEM_basis_at_x(elm_data, fe_data, space_index, x);
  REAL* phi = fe_data->phi[space_index];

  if (scal_or_vec == 0) {  // Scalar Element
    coef[0] = 0.0;
    for (j = 0; j < dof_per_elm; j++) {
      coef[0] += u[j] * phi[j];
    }
    val[0] = coef[0];
  } else {  // Vector Element
    for (i = 0; i < dim; i++) {
      coef[i] = 0.0;
      for (j = 0; j < dof_per_elm; j++) {
        coef[i] += u[j] * phi[j * dim + i];
      }
      val[i] = coef[i];
    }
  }

  return;
}
/******************************************************************************/

/*!
 * \fn void fe_interpolation_to_quadpt(REAL* val,fe_local_data*
 * fe_data,simplex_local_data* elm_data,INT space_index,INT quadpt)
 *
 * \brief Interpolate a finite-element approximation to a quadrature point in
 * the given element using the given type of elements.
 *
 * \note We assume u is contained in fe_data
 *
 * \param fe_data     Local FE space data
 * \param elm_data    Local Mesh Data
 * \param space_index Index of fe space inside fe system
 * \param quadpt      Index of quadrature point in elment to interpolate to
 *
 * \return val        Pointer to value of approximation at given quadpt
 *
 */
void fe_interpolation_to_quadpt(REAL* val, fe_local_data* fe_data,
                                simplex_local_data* elm_data, INT space_index,
                                INT quadpt) {
  INT i, j;

  // Get FE and Mesh data
  INT dof_per_elm = fe_data->n_dof_per_space[space_index];
  INT scal_or_vec = fe_data->scal_or_vec[space_index];
  INT dim = elm_data->dim;
  REAL* u = fe_data->u_local;
  for (i = 0; i < space_index; i++) u += fe_data->n_dof_per_space[i];

  // Spot to store data
  REAL coef[dim];

  // Grab basis functions on element at point x
  get_FEM_basis_at_quadpt(elm_data, fe_data, space_index, quadpt);
  REAL* phi = fe_data->phi[space_index];

  if (scal_or_vec == 0) {  // Scalar Element
    coef[0] = 0.0;
    for (j = 0; j < dof_per_elm; j++) {
      coef[0] += u[j] * phi[j];
    }
    val[0] = coef[0];
  } else {  // Vector Element
    for (i = 0; i < dim; i++) {
      coef[i] = 0.0;
      for (j = 0; j < dof_per_elm; j++) {
        coef[i] += u[j] * phi[j * dim + i];
      }
      val[i] = coef[i];
    }
  }

  return;
}
/******************************************************************************/

/*!
 * \fn void fe_dinterp_to_x(REAL* val,REAL* u,REAL* x,fe_local_data*
 * fe_data,simplex_local_data* elm_data,INT space_index)
 *
 * \brief Interpolate the derivative of a finite-element approximation to any
 * other point in the given element using the given type of elements.
 *
 * \note We assume u is given and properly ordered on the given element
 * \note Since the "type" of derivative depends on the FE type, we will have to
 *       check for various cases
 *
 *
 * \param u           Values of FEM approximation at DoF of space on element
 * only
 * \param x           Coordinates where to compute value
 * \param fe_data     Local FE space data
 * \param elm_data    Local Mesh Data
 * \param space_index Index of fe space inside fe system
 *
 * \return val        Pointer to value of derivative of approximation at given x
 *
 */
void fe_dinterp_to_x(REAL* val, REAL* u, REAL* x, fe_local_data* fe_data,
                     simplex_local_data* elm_data, INT space_index) {
  INT i, j, k;

  // Get FE and Mesh data
  INT dof_per_elm = fe_data->n_dof_per_space[space_index];
  INT dim = elm_data->dim;
  INT fe_type = fe_data->fe_types[space_index];

  // Spot to store data
  REAL coef[dim * dim];

  // Grab basis functions on element at point x
  get_FEM_basis_at_x(elm_data, fe_data, space_index, x);
  REAL* dphi = fe_data->dphi[space_index];

  // Determine what type of space it is and interpolate appropriately
  INT grad_type = 0;
  // Don't compute gradients for these Spaces
  if (fe_type == 0 || fe_type == 99) grad_type = 0;
  // Derivatives are scalar-valued
  if ((fe_type == 20 && dim == 2) || fe_type == 30) grad_type = 1;
  // Derivatives are vector-valued
  if ((fe_type == 20 && dim == 3) || (fe_type > 0 && fe_type < 20))
    grad_type = 2;
  // Derivates are matrix-valued
  if (fe_type == 60) grad_type = 3;

  // Build interpolant
  if (grad_type == 0) {
    // Don't compute derivative
    for (i = 0; i < dim; i++) val[i] = 0.0;
  } else if (grad_type == 1) {
    // Scalar-valued derivatives
    coef[0] = 0.0;
    for (j = 0; j < dof_per_elm; j++) {
      coef[0] += u[j] * dphi[j];
    }
    val[0] = coef[0];
  } else if (grad_type == 2) {
    // Vector-valued derivatives
    for (i = 0; i < dim; i++) {
      coef[i] = 0.0;
      for (j = 0; j < dof_per_elm; j++) {
        coef[i] += u[j] * dphi[j * dim + i];
      }
      val[i] = coef[i];
    }
  } else if (grad_type == 3) {
    // Matrix-valued derivatives
    for (k = 0; k < dim; k++) {
      for (i = 0; i < dim; i++) {
        coef[k * dim + i] = 0.0;
        for (j = 0; j < dof_per_elm; j++) {
          coef[k * dim + i] += u[j] * dphi[j * dim * dim + k * dim + i];
        }
        val[k * dim + i] = coef[k * dim + i];
      }
    }
  } else {
    check_error(ERROR_FE_TYPE, __FUNCTION__);
  }

  return;
}
/******************************************************************************/

/*!
 * \fn void fe_dinterp_to_quadpt(REAL* val,fe_local_data*
 * fe_data,simplex_local_data* elm_data,INT space_index,INT quadpt)
 *
 * \brief Interpolate the derivative of a finite-element approximation to a
 * quadrature point in the given element using the given type of elements.
 *
 * \note Since the "type" of derivative depends on the FE type, we will have to
 *       check for various cases
 *
 * \note We assume u is contained in fe_data
 *
 * \param fe_data     Local FE space data
 * \param elm_data    Local Mesh Data
 * \param space_index Index of fe space inside fe system
 * \param quadpt      Index of quadrature point in elment to interpolate to
 *
 * \return val        Pointer to value of derivative of approximation at given
 * quad point
 *
 */
void fe_dinterp_to_quadpt(REAL* val, fe_local_data* fe_data,
                          simplex_local_data* elm_data, INT space_index,
                          INT quadpt) {
  INT i, j, k;

  // Get FE and Mesh data
  INT dof_per_elm = fe_data->n_dof_per_space[space_index];
  INT dim = elm_data->dim;
  INT fe_type = fe_data->fe_types[space_index];
  REAL* u = fe_data->u_local;
  for (i = 0; i < space_index; i++) u += fe_data->n_dof_per_space[i];

  // Spot to store data
  REAL coef[dim * dim];

  // Grab basis functions on element at point x
  get_FEM_basis_at_quadpt(elm_data, fe_data, space_index, quadpt);
  REAL* dphi = fe_data->dphi[space_index];

  // Determine what type of space it is and interpolate appropriately
  INT grad_type = 0;
  // Don't compute gradients for these Spaces
  if (fe_type == 0 || fe_type == 99) grad_type = 0;
  // Derivatives are scalar-valued
  if ((fe_type == 20 && dim == 2) || fe_type == 30) grad_type = 1;
  // Derivatives are vector-valued
  if ((fe_type == 20 && dim == 3) || (fe_type > 0 && fe_type < 20))
    grad_type = 2;
  // Derivates are matrix-valued
  if (fe_type == 60) grad_type = 3;

  // Build interpolant
  if (grad_type == 0) {
    // Don't compute derivative
    for (i = 0; i < dim; i++) val[i] = 0.0;
  } else if (grad_type == 1) {
    // Scalar-valued derivatives
    coef[0] = 0.0;
    for (j = 0; j < dof_per_elm; j++) {
      coef[0] += u[j] * dphi[j];
    }
    val[0] = coef[0];
  } else if (grad_type == 2) {
    // Vector-valued derivatives
    for (i = 0; i < dim; i++) {
      coef[i] = 0.0;
      for (j = 0; j < dof_per_elm; j++) {
        coef[i] += u[j] * dphi[j * dim + i];
      }
      val[i] = coef[i];
    }
  } else if (grad_type == 3) {
    // Matrix-valued derivatives
    for (k = 0; k < dim; k++) {
      for (i = 0; i < dim; i++) {
        coef[k * dim + i] = 0.0;
        for (j = 0; j < dof_per_elm; j++) {
          coef[k * dim + i] += u[j] * dphi[j * dim * dim + k * dim + i];
        }
        val[k * dim + i] = coef[k * dim + i];
      }
    }
  } else {
    check_error(ERROR_FE_TYPE, __FUNCTION__);
  }

  return;
}
/******************************************************************************/

/*!
 * \fn void blockfe_interpolation_to_x(REAL* val,REAL* u,REAL* x,fe_local_data*
 * fe_data,simplex_local_data* elm_data)
 *
 * \brief Interpolate a finite-element approximation to any other point in the
 *        given element for ALL FE spaces in system
 *
 * \note We assume u is given and properly ordered on the given element for each
 * space
 *
 * \param u           Values of FEM approximation at DoF of all spaces on
 * element only
 * \param x           Coordinates where to compute value
 * \param fe_data     Local FE space data
 * \param elm_data    Local Mesh Data
 *
 * \return val        Pointer to value of approximation at given x for all
 * spaces
 *
 */
void blockfe_interpolation_to_x(REAL* val, REAL* u, REAL* x,
                                fe_local_data* fe_data,
                                simplex_local_data* elm_data) {
  INT i;
  // Get FE and Mesh data
  INT nspaces = fe_data->nspaces;
  INT* dof_per_elm = fe_data->n_dof_per_space;
  INT* scal_or_vec = fe_data->scal_or_vec;
  INT dim = elm_data->dim;

  // Spot to store data per space
  REAL* val_space = val;
  REAL* u_space = u;

  // Loop over spaces and perform individual interpolation
  for (i = 0; i < nspaces; i++) {
    fe_interpolation_to_x(val_space, u_space, x, fe_data, elm_data, i);
    if (scal_or_vec[i] == 0) {
      // Scalar quantity
      val_space++;
    } else {
      // Vector quantity
      val_space += dim;
    }
    u_space += dof_per_elm[i];
  }

  return;
}
/******************************************************************************/

/*!
 * \fn void blockfe_interpolation_to_quadpt(REAL* val,fe_local_data*
 * fe_data,simplex_local_data* elm_data,INT quadpt)
 *
 * \brief Interpolate a finite-element approximation to a quadrature point in
 * the given element using the given type of elements for ALL FE spaces in
 * system
 *
 * \note We assume u is contained in fe_data for each space
 *
 * \param fe_data     Local FE space data
 * \param elm_data    Local Mesh Data
 * \param quadpt      Index of quadrature point in elment to interpolate to
 *
 * \return val        Pointer to value of approximation for all spaces at given
 * quadpt
 *
 */
void blockfe_interpolation_to_quadpt(REAL* val, fe_local_data* fe_data,
                                     simplex_local_data* elm_data, INT quadpt) {
  INT i;

  // Get FE and Mesh data
  INT nspaces = fe_data->nspaces;
  INT* scal_or_vec = fe_data->scal_or_vec;
  INT dim = elm_data->dim;

  // Spot to store data per space
  REAL* val_space = val;

  // Loop over spaces and perform individual interpolation
  for (i = 0; i < nspaces; i++) {
    fe_interpolation_to_quadpt(val_space, fe_data, elm_data, i, quadpt);
    if (scal_or_vec[i] == 0) {
      // Scalar quantity
      val_space++;
    } else {
      // Vector quantity
      val_space += dim;
    }
  }

  return;
}
/******************************************************************************/

/*!
 * \fn void blockfe_dinterp_to_x(REAL* val,REAL* u,REAL* x,fe_local_data*
 * fe_data,simplex_local_data* elm_data)
 *
 * \brief Interpolate derivative of a finite-element approximation to any other
 * point in the given element for ALL FE spaces in system
 *
 * \note We assume u is given and properly ordered on the given element for each
 * space
 *
 * \param u           Values of FEM approximation at DoF of all spaces on
 * element only
 * \param x           Coordinates where to compute value
 * \param fe_data     Local FE space data
 * \param elm_data    Local Mesh Data
 *
 * \return val        Pointer to value of derivative of approximation at given x
 * for all spaces
 *
 */
void blockfe_dinterp_to_x(REAL* val, REAL* u, REAL* x, fe_local_data* fe_data,
                          simplex_local_data* elm_data) {
  INT i;

  // Get FE and Mesh data
  INT nspaces = fe_data->nspaces;
  INT fe_type;
  INT* dof_per_elm = fe_data->n_dof_per_space;
  INT dim = elm_data->dim;

  // Spot to store data per space
  REAL* val_space = val;
  REAL* u_space = u;

  // Loop over spaces and call individual interpolation routines
  for (i = 0; i < nspaces; i++) {
    fe_type = fe_data->fe_types[i];
    fe_dinterp_to_x(val_space, u_space, x, fe_data, elm_data, i);
    // Derivatives are scalar-valued
    if ((fe_type == 20 && dim == 2) || fe_type == 30) val_space++;
    // Derivatives are vector-valued
    if ((fe_type == 20 && dim == 3) || (fe_type > 0 && fe_type < 20))
      val_space += dim;
    // Derivates are matrix-valued
    if (fe_type == 60) val_space += dim * dim;

    // Update approximation pointer
    u_space += dof_per_elm[i];
  }

  return;
}
/******************************************************************************/

/*!
 * \fn void blockfe_dinterp_to_quadpt(REAL* val,fe_local_data*
 * fe_data,simplex_local_data* elm_data,INT quadpt)
 *
 * \brief Interpolate derivative of a finite-element approximation to a
 * quadrature point in the given element using the given type of elements for
 * ALL FE spaces in system
 *
 * \note We assume u is contained in fe_data for each space
 *
 * \param fe_data     Local FE space data
 * \param elm_data    Local Mesh Data
 * \param quadpt      Index of quadrature point in elment to interpolate to
 *
 * \return val        Pointer to derivative of approximation for all spaces at
 * given quadpt
 *
 */
void blockfe_dinterp_to_quadpt(REAL* val, fe_local_data* fe_data,
                               simplex_local_data* elm_data, INT quadpt) {
  INT i;

  // Get FE and Mesh data
  INT fe_type;
  INT nspaces = fe_data->nspaces;
  INT dim = elm_data->dim;

  // Spot to store data per space
  REAL* val_space = val;

  // Loop over spaces and call individual interpolation routines
  for (i = 0; i < nspaces; i++) {
    fe_type = fe_data->fe_types[i];
    fe_dinterp_to_quadpt(val_space, fe_data, elm_data, i, quadpt);
    // Derivatives are scalar-valued
    if ((fe_type == 20 && dim == 2) || fe_type == 30) val_space++;
    // Derivatives are vector-valued
    if ((fe_type == 20 && dim == 3) || (fe_type > 0 && fe_type < 20))
      val_space += dim;
    // Derivates are matrix-valued
    if (fe_type == 60) val_space += dim * dim;
  }

  return;
}
/******************************************************************************/

/**************** Projection Routines *******************************/
/********************************************************************/

/****************************************************************************************************************************/
/*!
 * \fn static REAL rt0_face_basis_normal_trace(scomplex *sc, INT DOF)
 *
 * \brief Returns phi_DOF . f_norm on face DOF (constant along the face)
 *        for the RT0 (FEtype 30) basis as constructed in rt0_basis().
 *
 *        Used by FE_Evaluate_DOF / blockFE_Evaluate_DOF for FEtype 30 to
 *        recover the FE-coefficient interpretation of the DOF: hazmath's
 *        RT0 basis has phi_DOF . f_norm = sigma * f_area * h_signed
 *        (= sigma * sign_h * dim * |T|), which is +/- the standard
 *        normalisation depending on the local face-vertex order vs.
 *        f_norm.  Without this scaling, blockFE_Evaluate_DOF would return
 *        the average normal flux instead of the FE coefficient, yielding
 *        wrong-sign Dirichlet boundary values whenever sigma * sign_h = -1.
 *
 *        The value is consistent across the (up to two) elements adjacent
 *        to face DOF, so we pick the first one we find via el_f.
 */
static REAL rt0_face_basis_normal_trace(scomplex *sc, INT DOF)
{
  sc_fem *fem = sc->fem;
  INT dim = sc->dim;
  INT j, k, c;

  /* Find first element T adjacent to face DOF via el_f.  el_f is small
   * (dim+1 entries per element) so a linear scan is fine. */
  INT T = -1;
  for (INT e = 0; e < fem->ns_leaf; e++) {
    INT a = fem->el_f->IA[e], b = fem->el_f->IA[e+1];
    for (k = a; k < b; k++) {
      if (fem->el_f->JA[k] == DOF) { T = e; break; }
    }
    if (T >= 0) break;
  }
  if (T < 0) check_error(ERROR_FE_TYPE, __FUNCTION__);

  INT *el_v_T = fem->el_v->JA + fem->el_v->IA[T];
  INT *f_v_DOF = fem->f_v->JA  + fem->f_v->IA[DOF];

  /* Map face vertices (global) to local indices in T. */
  INT v_on_face_local[3] = {-1, -1, -1};
  for (k = 0; k < dim; k++) {
    for (j = 0; j < dim+1; j++) {
      if (el_v_T[j] == f_v_DOF[k]) { v_on_face_local[k] = j; break; }
    }
  }

  /* Local index of the vertex opposite face DOF. */
  INT opp = -1;
  for (j = 0; j < dim+1; j++) {
    INT on_face = 0;
    for (k = 0; k < dim; k++) if (v_on_face_local[k] == j) { on_face = 1; break; }
    if (!on_face) { opp = j; break; }
  }

  /* Vertices of T and the gradients of the barycentric coordinates. */
  REAL xv_T[(3+1)*3];
  for (j = 0; j < dim+1; j++)
    for (c = 0; c < dim; c++)
      xv_T[j*dim + c] = sc->x[el_v_T[j]*dim + c];

  REAL ref_map[3*3];
  REAL dlam[(3+1)*3];
  compute_refelm_mapping(ref_map, dlam, xv_T, dim);

  /* sigma = (dim-1)! * det(M),  M[c,k] = dlam[v_on_face_local[k]*dim + c]. */
  REAL M[3*3];
  for (c = 0; c < dim; c++)
    for (k = 0; k < dim; k++)
      M[c*dim+k] = dlam[v_on_face_local[k]*dim + c];

  REAL fac = 1.0;
  for (k = 2; k < dim; k++) fac *= (REAL)k;
  REAL sigma = fac * haz_det(dim, M);

  /* h_signed = (x_face_centroid - x_opp) . f_norm. */
  REAL h_signed = 0.0;
  for (c = 0; c < dim; c++) {
    REAL diff = fem->f_mid[DOF*dim + c] - xv_T[opp*dim + c];
    h_signed += diff * fem->f_norm[DOF*dim + c];
  }

  /* phi_DOF . f_norm = sigma * f_area * h_signed (constant on face). */
  return sigma * fem->f_area[DOF] * h_signed;
}
/****************************************************************************************************************************/

/****************************************************************************************************************************/
/*!
 * \fn REAL FE_Evaluate_DOF(void (*expr)(REAL *,REAL *,REAL,void *),fespace
 * *FE,scomplex *sc,REAL time,INT DOF)
 *
 * \brief Evaluate a given analytical function on the specific degree of freedom
 * of the finite-element space given
 *
 * \param expr 	    Function call to analytical expression
 * \param FE        FE Space
 * \param mesh      Mesh Data
 * \param time      Physical time to evaluate function at
 * \param DOF       DOF index to evaluate (start at 0)
 *
 * \return val      FE approximation of function on fespace
 *
 */
REAL FE_Evaluate_DOF(void (*expr)(REAL*, REAL*, REAL, void*), fespace* FE,
                     scomplex* sc, REAL time, INT DOF) {
  sc_fem* fem = sc->fem;
  INT dim = sc->dim;
  INT j, m;
  REAL x[dim + 1];
  INT nv = sc->nv;
  INT ndof = FE->ndof;
  INT FEtype = FE->FEtype;
  INT nq1d = 3;  // If quadrature not given, fix order.
  REAL val = -666e+00;
  REAL* valx = NULL;

  // Needed for face bubbles
  INT face_vertex[dim + 1];
  // Needed for MINI element
  INT* loc_el_v = (INT*)calloc((dim + 1), sizeof(INT));
  INT elv;
  REAL dp1fact = 0.0;  // (dim+1)!
  REAL bubcoef = 0.0;  // (2dim+1)! / (d! |el_vol|)
  REAL expronv = 0.0;  // function on each vertex of element

  // P0 elements u[dof] = 1/elvol \int_el u
  if (FEtype == 0) {
    val = (1.0 / fem->el_vol[DOF]) *
          integrate_elm(expr, 1, 0, nq1d, NULL, sc, time, DOF);

    // Lagrange Elements u[dof] = u[x_i]
  } else if (FEtype > 0 && FEtype < 10) {
    for (j = 0; j < dim; j++) x[j] = FE->cdof->x[j * ndof + DOF];
    (*expr)(&val, x, time, &(FE->dof_flag[DOF]));

    // Nedelec u[dof] = (1/elen) \int_edge u*t_edge
  } else if (FEtype == 20) {
    val =
        (1.0 / fem->ed_len[DOF]) *
        integrate_edge_vector_tangent(expr, dim, 0, nq1d, NULL, sc, time, DOF);

    // Raviart-Thomas u[dof] = (1/farea \int_face u*n_face) / (phi_DOF . f_norm)
    // The division by phi . f_norm (= sigma * f_area * h_signed) recovers
    // the FE-coefficient interpretation of the DOF for hazmath's RT0
    // basis, which is NOT scaled to phi . f_norm = +1 on its own face.
  } else if (FEtype == 30) {
    val = (1.0 / fem->f_area[DOF]) *
          integrate_face_vector_normal(expr, dim, 0, nq1d, NULL, sc, time, DOF);
    val /= rt0_face_basis_normal_trace(sc, DOF);

    // Face Bubbles
    // For now, we assume face bubbles only and only in 2D or 3D.
    // Here we compute the integral over the face, but then subtract off the
    // linear components:
    // u[dof] = (int_f v*n_f - |f|/dim * sum(vertices on face) v(i)*n_f) / int_f
    // phi_f*n_f Note that since phi_f = 2^d lam_i lam_j ..., we have int_f
    // phi_f*n_f = 2^d (d-1)! / (2d-1)! |f|
  } else if (FEtype >= 60 && FEtype < 70) {
    valx = (REAL*)calloc(dim, sizeof(REAL));
    val = integrate_face_vector_normal(expr, dim, 0, nq1d, NULL, sc, time, DOF);
    get_incidence_row(DOF, fem->f_v, face_vertex);
    for (m = 0; m < dim; m++) {
      x[0] = sc->x[face_vertex[m] * dim];
      x[1] = sc->x[face_vertex[m] * dim + 1];
      if (dim == 3) x[2] = sc->x[face_vertex[m] * dim + 2];
      // The following only works for 2D
      (*expr)(valx, x, time, &(FE->dof_flag[DOF]));
      for (j = 0; j < dim; j++)
        val += -(fem->f_area[DOF] / dim) * fem->f_norm[DOF * dim + j] * valx[j];
    }
    // Divide by int_f \phi_f*n_f
    if (dim == 2) {  // In 2D, int_f \phi_f*n_f = 2/3 |f|
      val = 1.5 * val / (fem->f_area[DOF]);
    } else if (dim == 3) {  // In 3D, int_f \phi_f*n_f = 2/15 |f|
      val = 7.5 * val / (fem->f_area[DOF]);
    } else {
      check_error(ERROR_DIM, __FUNCTION__);
    }

    // Constraint Element just grab constant value
  } else if (FEtype == 99) {
    x[0] = 0.0;
    x[1] = 0.0;
    x[2] = 0.0;
    (*expr)(&val, x, time, &(FE->dof_flag[DOF]));

    // Element bubble routines (for now just MINI)
  } else if (FEtype == 103) {  // MINI
    // First check if the DOF is a vertex (linear) or element (bubble)
    if (DOF < nv) {  // Vertex DoF: val = f(vertex)
      for (j = 0; j < dim; j++) x[j] = FE->cdof->x[j * ndof + DOF];
      (*expr)(&val, x, time, &(FE->dof_flag[DOF]));
    } else {  // bubble DoF: val = int_elm (f) - sum_v_on_elm f(v)*int_elm
              // (lam_v)
      // Precompute some values:
      if (dim == 1) {
        dp1fact = 0.5 * fem->el_vol[DOF - nv];
        bubcoef = 6.0 / fem->el_vol[DOF - nv];
      } else if (dim == 2) {
        dp1fact = (1.0 / 3.0) * fem->el_vol[DOF - nv];
        bubcoef = 60.0 / fem->el_vol[DOF - nv];
      } else if (dim == 3) {
        dp1fact = 0.25 * fem->el_vol[DOF - nv];
        bubcoef = 840.0 / fem->el_vol[DOF - nv];
      } else {  // Not implmented above dim==3
        check_error(ERROR_DIM, __FUNCTION__);
      }
      // First get vertices on the element and evaluate function at each Vertex
      // and add up
      val = 0.0;
      get_incidence_row(DOF - nv, fem->el_v, loc_el_v);
      for (j = 0; j < (dim + 1); j++) {
        elv = loc_el_v[j];
        for (m = 0; m < dim; m++) x[m] = FE->cdof->x[m * ndof + elv];
        (*expr)(&expronv, x, time, &(sc->bndry[elv]));
        val += expronv * dp1fact;
      }
      // Integrate function over element and add
      val = bubcoef *
            (integrate_elm(expr, 1, 0, nq1d, NULL, sc, time, DOF - nv) - val);
    }
    // No other FEM types implemented
  } else {
    check_error(ERROR_FE_TYPE, __FUNCTION__);
  }

  if (loc_el_v) free(loc_el_v);

  return val;
}
/****************************************************************************************************************************/

/****************************************************************************************************************************/
/*!
 * \fn void FE_Evaluate(REAL* val,void (*expr)(REAL *,REAL *,REAL,void
 * *),fespace *FE,scomplex *sc,REAL time)
 *
 * \brief Evaluate (Project) a given function (analytic expression) on the given
 * finite-element space.
 *
 * \param expr 	      Function call to analytical expression
 * \param FE          FE Space
 * \param mesh        Mesh Data
 * \param time        Physical time to evaluate function at
 *
 * \return val        FE approximation of function on fespace
 *
 * \note Just calls FE_Evalue_DOF in a loop over all DOF
 *
 */
void FE_Evaluate(REAL* val, void (*expr)(REAL*, REAL*, REAL, void*),
                 fespace* FE, scomplex* sc, REAL time) {
  INT i;

  for (i = 0; i < FE->ndof; i++) {
    val[i] = FE_Evaluate_DOF(expr, FE, sc, time, i);
  }

  return;
}
/****************************************************************************************************************************/

/****************************************************************************************************************************/
/*!
 * \fn REAL blockFE_Evaluate_DOF(void (*expr)(REAL *,REAL *,REAL,void
 * *),block_fespace *FE,scomplex *sc,REAL time,INT comp,INT DOF)
 *
 * \brief Evaluate a given analytical function on the specific degree of freedom
 * of the block finite-element space given
 *
 * \param expr 	    Function call to analytical expression
 * \param FE        FE Space
 * \param mesh      Mesh Data
 * \param time      Physical time to evaluate function at
 * \param comp      FE block to consider (indexes at 0)
 * \param DOF       DOF index to evaluate (start at 0)
 *
 * \return val         FE approximation of function on fespace
 *
 * \note For all "integrals" we use the midpoint rule
 *
 */
REAL blockFE_Evaluate_DOF(void (*expr)(REAL*, REAL*, REAL, void*),
                          block_fespace* FE, scomplex* sc, REAL time, INT comp,
                          INT DOF) {
  sc_fem* fem = sc->fem;
  INT dim = sc->dim;
  INT i, j, m;
  INT nq1d = 3;  // Number of quadrature points in 1D if not given.
  REAL x[dim + 1];
  INT FEtype = FE->var_spaces[comp]->FEtype;
  INT ndof = FE->var_spaces[comp]->ndof;
  INT nv = sc->nv;
  REAL valx[dim * FE->nspaces];
  INT local_dim = 0;
  REAL val = -666e+00;
  INT face_vertex[dim + 1];

  // Needed for MINI element
  INT* loc_el_v = (INT*)calloc((dim + 1), sizeof(INT));
  INT elv;
  REAL dp1fact = 0.0;               // (dim+1)!
  REAL bubcoef = 0.0;               // (2dim+1)! / (d! |el_vol|)
  REAL expronv[dim * FE->nspaces];  // function on each vertex of element

  for (i = 0; i < comp; i++) {
    if (FE->var_spaces[i]->scal_or_vec == 0 &&
        FE->var_spaces[i]->FEtype != 61) {
      local_dim += 1;
    } else if (FE->var_spaces[i]->FEtype == 61) {  // Bubble Element
      local_dim += 0;  // Assuming bubbles are written such that linears follow
                       // it immediately
    } else {           // Vector Element
      local_dim += dim;
    }
  }

  // P0 elements u[dof] = 1/elvol \int_el u
  if (FEtype == 0) {
    val = (1.0 / fem->el_vol[DOF]) *
          integrate_elm(expr, FE->nun, local_dim, nq1d, NULL, sc, time, DOF);

    // Lagrange Elements u[dof] = u[x_i]
  } else if (FEtype > 0 && FEtype < 10) {
    for (j = 0; j < dim; j++) {
      x[j] = FE->var_spaces[comp]->cdof->x[j * ndof + DOF];
    }
    (*expr)(valx, x, time, &(FE->var_spaces[comp]->dof_flag[DOF]));
    val = valx[local_dim];
    // Nedelec u[dof] = (1/elen) \int_edge u*t_edge
  } else if (FEtype == 20) {
    val = (1.0 / fem->ed_len[DOF]) *
          integrate_edge_vector_tangent(expr, FE->nun, local_dim, nq1d, NULL,
                                        sc, time, DOF);

    // Raviart-Thomas u[dof] = (1/farea \int_face u*n_face) / (phi_DOF . f_norm)
    // See note at FE_Evaluate_DOF case 30 above for the rationale on the
    // basis-normalization division.
  } else if (FEtype == 30) {
    val = (1.0 / fem->f_area[DOF]) *
          integrate_face_vector_normal(expr, FE->nun, local_dim, nq1d, NULL, sc,
                                       time, DOF);
    val /= rt0_face_basis_normal_trace(sc, DOF);

    // Face Bubbles
    // For now, we assume face bubbles only and only in 2D or 3D
    // Here we compute the integral over the face, but then subtract off the
    // linear components:
    // u[dof] = (int_f v*n_f - |f|/dim * sum(vertices on face) v(i)*n_f) / int_f
    // phi_f*n_f Note that since phi_f = 2^d lam_i lam_j ..., we have int_f
    // phi_f*n_f = 2^d (d-1)! / (2d-1)! |f|
  } else if (FEtype >= 60 && FEtype < 70) {
    val = integrate_face_vector_normal(expr, FE->nun, local_dim, nq1d, NULL, sc,
                                       time, DOF);
    get_incidence_row(DOF, fem->f_v, face_vertex);
    for (m = 0; m < dim; m++) {
      x[0] = sc->x[face_vertex[m] * dim];
      x[1] = sc->x[face_vertex[m] * dim + 1];
      if (dim == 3) x[2] = sc->x[face_vertex[m] * dim + 2];
      (*expr)(valx, x, time, &(FE->var_spaces[comp]->dof_flag[DOF]));
      for (j = 0; j < dim; j++)
        val += -(fem->f_area[DOF] / dim) * fem->f_norm[DOF * dim + j] *
               valx[local_dim + j];
    }
    // Divide by int_f \phi_f*n_f
    if (dim == 2) {  // In 2D, int_f \phi_f*n_f = 2/3 |f|
      val = 1.5 * val / (fem->f_area[DOF]);
    } else if (dim == 3) {  // In 3D, int_f \phi_f*n_f = 2/15 |f|
      val = 7.5 * val / (fem->f_area[DOF]);
    } else {
      check_error(ERROR_DIM, __FUNCTION__);
    }
    // Constraint Element just grab constant value
  } else if (FEtype == 99) {
    x[0] = 0.0;
    x[1] = 0.0;
    x[2] = 0.0;
    (*expr)(valx, x, time, &(FE->var_spaces[comp]->dof_flag[DOF]));
    val = valx[local_dim];
  } else if (FEtype == 103) {  // MINI
    // First check if the DOF is a vertex (linear) or element (bubble)
    if (DOF < nv) {  // Vertex DoF: val = f(vertex)
      for (j = 0; j < dim; j++) {
        x[j] = FE->var_spaces[comp]->cdof->x[j * ndof + DOF];
      }
      (*expr)(valx, x, time, &(FE->var_spaces[comp]->dof_flag[DOF]));
      val = valx[local_dim];
    } else {  // bubble DoF: val = int_elm (f) - sum_v_on_elm f(v)*int_elm
              // (lam_v)
      // Precompute some values:
      if (dim == 1) {
        dp1fact = 0.5 * fem->el_vol[DOF - nv];
        bubcoef = 6.0 / fem->el_vol[DOF - nv];
      } else if (dim == 2) {
        dp1fact = (1.0 / 3.0) * fem->el_vol[DOF - nv];
        bubcoef = 60.0 / fem->el_vol[DOF - nv];
      } else if (dim == 3) {
        dp1fact = 0.25 * fem->el_vol[DOF - nv];
        bubcoef = 840.0 / fem->el_vol[DOF - nv];
      } else {  // Not implmented above dim==3
        check_error(ERROR_DIM, __FUNCTION__);
      }
      // First get vertices on the element and evaluate function at each Vertex
      // and add up
      val = 0.0;
      get_incidence_row(DOF - nv, fem->el_v, loc_el_v);
      for (j = 0; j < (dim + 1); j++) {
        elv = loc_el_v[j];
        for (m = 0; m < dim; m++)
          x[m] = FE->var_spaces[comp]->cdof->x[m * ndof + elv];
        (*expr)(expronv, x, time, &(sc->bndry[elv]));
        val += expronv[local_dim] * dp1fact;
      }
      // Integrate function over element and add
      val = bubcoef * (integrate_elm(expr, FE->nun, local_dim, nq1d, NULL, sc,
                                     time, DOF - nv) -
                       val);
    }
    // No other FEM types implemented
  } else {
    check_error(ERROR_FE_TYPE, __FUNCTION__);
  }

  if (loc_el_v) free(loc_el_v);

  return val;
}
/****************************************************************************************************************************/

/****************************************************************************************************************************/
/*!
 * \fn void blockFE_Evaluate(REAL* val,void (*expr)(REAL *,REAL *,REAL,void
 * *),block_fespace *FE,scomplex *sc,REAL time)
 *
 * \brief Evaluate (Project) a given analytical function on the block
 * finite-element space given.
 *
 * \param expr 	    Function call to analytical expression
 * \param FE        block FE Space for multiple variables
 * \param mesh      Mesh Data
 * \param time      Physical time to evaluate function at
 * \param val       FE approximation of function on fespace
 *
 */
void blockFE_Evaluate(REAL* val, void (*expr)(REAL*, REAL*, REAL, void*),
                      block_fespace* FE, scomplex* sc, REAL time) {
  int i, k;
  INT entry = 0;

  for (k = 0; k < FE->nspaces; k++) {
    for (i = 0; i < FE->var_spaces[k]->ndof; i++) {
      val[entry] = blockFE_Evaluate_DOF(expr, FE, sc, time, k, i);
      entry++;
    }
  }

  return;
}
/****************************************************************************************************************************/

/****************************************************************************************************************************/
/*!
 * \fn void blockFE_EvaluateBoundary(REAL* val,void (*expr)(REAL *,REAL
 * *,REAL,void *),block_fespace *FE,scomplex *sc,REAL time)
 *
 * \brief Evaluate (Project) a given analytical function on the block
 *        finite-element space given only at Dirichlet DoF
 *
 * \param expr 	    Function call to analytical expression
 * \param FE        block FE Space for multiple variables
 * \param mesh      Mesh Data
 * \param time      Physical time to evaluate function at
 * \param val       FE approximation of function on fespace
 *
 */
void blockFE_EvaluateBoundary(REAL* val,
                              void (*expr)(REAL*, REAL*, REAL, void*),
                              block_fespace* FE, scomplex* sc, REAL time) {
  int i, k;
  INT entry = 0;
  INT nspaces = FE->nspaces;
  INT ndof = 0;

  for (k = 0; k < nspaces; k++) {
    ndof = FE->var_spaces[k]->ndof;
    for (i = 0; i < ndof; i++) {
      if (FE->var_spaces[k]->dirichlet[i] == 1) {
        val[entry] = blockFE_Evaluate_DOF(expr, FE, sc, time, k, i);
      }
      entry++;
    }
  }

  return;
}
/****************************************************************************************************************************/

/***********************************************************************************************/
/*!
 * \fn void Project_to_Vertices(REAL* u_on_V,REAL *u,fespace *FE,scomplex *sc)
 *
 * \brief Interpolate a finite-element approximation to the vertices of a mesh
 *
 * \param u_on_V  Solution on vertices of mesh
 * \param u       Approximation to Interpolate
 * \param FE      FE space
 * \param mesh    Mesh Data
 *
 */
void Project_to_Vertices(REAL* u_on_V, REAL* u, fespace* FE, scomplex* sc) {
  INT dim = sc->dim;
  INT i, k, j;
  INT dof_per_elm = FE->dof_per_elm;
  INT v_per_elm = (dim + 1);
  INT scal_or_vec = FE->scal_or_vec;
  INT nv = sc->nv;
  REAL val[dim + 1];

  // Set up local data
  block_fespace temp_bfe;
  temp_bfe.nspaces = 1; temp_bfe.nun = 1; temp_bfe.nelm = FE->nelm;
  temp_bfe.ndof = FE->ndof; temp_bfe.nbdof = FE->nbdof;
  temp_bfe.var_spaces = (fespace**)malloc(sizeof(fespace*));
  temp_bfe.var_spaces[0] = FE;
  temp_bfe.dirichlet = FE->dirichlet; temp_bfe.dof_flag = FE->dof_flag;
  temp_bfe.simplex_data = NULL; temp_bfe.fe_data = NULL;
  simplex_local_data elm_data;
  fe_local_data fe_data;
  memset(&elm_data, 0, sizeof(simplex_local_data));
  memset(&fe_data, 0, sizeof(fe_local_data));
  initialize_localdata_elm(&elm_data, &fe_data, sc, &temp_bfe, 2);

  for (i = 0; i < FE->nelm; i++) {
    get_elmlocaldata(&elm_data, sc, i);
    get_felocaldata_elm(&fe_data, &temp_bfe, NULL, i);
    // Populate u_local from global solution
    for (k = 0; k < dof_per_elm; k++)
      fe_data.u_local[k] = u[fe_data.local_dof[k]];

    // Interpolate to each vertex of this element
    for (j = 0; j < v_per_elm; j++) {
      REAL* xv = elm_data.xv + j * dim;
      fe_interpolation_to_x(val, fe_data.u_local, xv, &fe_data, &elm_data, 0);

      if (scal_or_vec == 0) {
        u_on_V[elm_data.local_v[j]] = val[0];
      } else {
        for (k = 0; k < dim; k++) {
          u_on_V[k * nv + elm_data.local_v[j]] = val[k];
        }
      }
    }
  }

  free_simplexlocaldata(&elm_data);
  free_felocaldata(&fe_data);
  if (temp_bfe.var_spaces) free(temp_bfe.var_spaces);
  return;
}
/***********************************************************************************************/

/****************************************************************************************************************************/
/*!
 * \fn void get_unknown_component(dvector* u,dvector* ublock,block_fespace
 * *FE,INT comp)
 *
 * \brief Grab a component of a block FE function.
 *
 * \param u	         FE approximation of function on specific block of
 * fespace
 * \param ublock       FE vector in blocks
 * \param FE           block FE Space struct for multiple variables
 * \param comp         Which block to grab (starts count at 0)
 *
 */
void get_unknown_component(dvector* u, dvector* ublock, block_fespace* FE,
                           INT comp) {
  INT i = 0;
  INT entry = 0;

  for (i = 0; i < comp; i++) {
    entry += FE->var_spaces[i]->ndof;
  }

  for (i = 0; i < FE->var_spaces[comp]->ndof; i++) {
    u->val[i] = ublock->val[entry + i];
  }

  return;
}
/****************************************************************************************************************************/

/****************************************************************************************************************************/
/*!
 * \fn void set_unknown_component(dvector* u,dvector* ublock,block_fespace
 * *FE,INT comp)
 *
 * \brief Set a component of a block FE function
 *
 * \param u	         FE approximation of function on specific block of
 * fespace
 * \param ublock       FE vector in blocks
 * \param FE           block FE Space struct for multiple variables
 * \param comp         Which block to grab (starts count at 0)
 *
 */
void set_unknown_component(dvector* u, dvector* ublock, block_fespace* FE,
                           INT comp) {
  INT i = 0;
  INT entry = 0;

  for (i = 0; i < comp; i++) {
    entry += FE->var_spaces[i]->ndof;
  }

  for (i = 0; i < FE->var_spaces[comp]->ndof; i++) {
    ublock->val[entry + i] = u->val[i];
  }

  return;
}
/****************************************************************************************************************************/

/***********************************************************************************************/
/*!
 * \fn void get_grad_H1toNed(dCSRmat* Grad,scomplex* sc)
 *
 * \brief Computes Gradient operator.
 *        Applying the resulting matrix computes the gradient of an H1
 * approximation. Takes Nodal (H1) DOF vector to Edge (Nedelec) DOF vector
 *        Ordering determined by edge to node map: bigger node is +1 smaller is
 * -1
 *
 * \param Grad	     dCSRmat matrix that takes the gradient of an H1
 * approximation
 * \param mesh       Mesh data
 *
 * \note This only makes sense for P1 elements and for dimensions 2 or 3.
 *
 */
void get_grad_H1toNed(dCSRmat* Grad, scomplex* sc) {
  sc_fem* fem = sc->fem;
  INT i, j, k, rowa;
  INT nedge = fem->nedge;
  REAL oneoverlen;
  dCSRmat Gtmp;

  Gtmp.row = fem->ed_v->row;
  Gtmp.col = fem->ed_v->col;
  Gtmp.nnz = fem->ed_v->nnz;
  Gtmp.IA = (INT*)calloc(Gtmp.row + 1, sizeof(INT));
  Gtmp.JA = (INT*)calloc(Gtmp.nnz, sizeof(INT));
  Gtmp.val = (REAL*)calloc(Gtmp.nnz, sizeof(REAL));

  for (i = 0; i <= nedge; i++) {
    Gtmp.IA[i] = fem->ed_v->IA[i];
  }
  for (i = 0; i < Gtmp.nnz; i++) {
    Gtmp.JA[i] = fem->ed_v->JA[i];
  }

  for (i = 0; i < nedge; i++) {
    oneoverlen = 1.0 / (fem->ed_len[i]);
    rowa = fem->ed_v->IA[i];
    j = fem->ed_v->JA[rowa];
    k = fem->ed_v->JA[rowa + 1];
    if (j > k) {
      Gtmp.val[rowa] = oneoverlen;
      Gtmp.val[rowa + 1] = -oneoverlen;
    } else {
      Gtmp.val[rowa + 1] = oneoverlen;
      Gtmp.val[rowa] = -oneoverlen;
    }
  }

  *Grad = Gtmp;

  return;
}
/***********************************************************************************************/

/***********************************************************************************************/
/*!
 * \fn static void rt0_face_signs(scomplex* sc, REAL* sF)
 *
 * \brief For every face F (3D), sF[F] = sign(phi_F . n_F), where phi_F is the
 *        RT0 basis function of rt0_basis() and n_F = fem->f_norm[F]. The
 *        basis is oriented by sign(det[grad lambda at the vertices of F, in
 *        the order of f_v]), the operators below by f_norm; sF converts the
 *        second orientation to the first. phi_F . n_F has the same sign from
 *        both elements of F, so one element per face suffices.
 *
 * \note Ludmil Zikatanov 20261103 (with the help of Claude (Anthropic)).
 */
static void rt0_face_signs(scomplex* sc, REAL* sF) {
  sc_fem* fem = sc->fem;
  INT i, j, k, c, T, F;
  INT nface = fem->nface, ns = fem->ns_leaf;
  for (F = 0; F < nface; F++) sF[F] = 0.0;
  for (T = 0; T < ns; T++) {
    INT v[4];
    REAL xv[12], g[12], col[3][3], r[3], det;
    INT p = fem->el_v->IA[T];
    for (i = 0; i < 4; i++) {
      v[i] = fem->el_v->JA[p + i];
      for (j = 0; j < 3; j++) xv[i * 3 + j] = sc->x[v[i] * 3 + j];
    }
    /* barycentric gradients: rows of the inverse of [x1-x0, x2-x0, x3-x0] */
    for (i = 1; i < 4; i++)
      for (j = 0; j < 3; j++) col[i - 1][j] = xv[i * 3 + j] - xv[j];
    r[0] = col[1][1] * col[2][2] - col[1][2] * col[2][1];
    r[1] = col[1][2] * col[2][0] - col[1][0] * col[2][2];
    r[2] = col[1][0] * col[2][1] - col[1][1] * col[2][0];
    det = col[0][0] * r[0] + col[0][1] * r[1] + col[0][2] * r[2];
    for (j = 0; j < 3; j++) g[3 + j] = r[j] / det;
    r[0] = col[2][1] * col[0][2] - col[2][2] * col[0][1];
    r[1] = col[2][2] * col[0][0] - col[2][0] * col[0][2];
    r[2] = col[2][0] * col[0][1] - col[2][1] * col[0][0];
    for (j = 0; j < 3; j++) g[6 + j] = r[j] / det;
    r[0] = col[0][1] * col[1][2] - col[0][2] * col[1][1];
    r[1] = col[0][2] * col[1][0] - col[0][0] * col[1][2];
    r[2] = col[0][0] * col[1][1] - col[0][1] * col[1][0];
    for (j = 0; j < 3; j++) g[9 + j] = r[j] / det;
    for (j = 0; j < 3; j++) g[j] = -(g[3 + j] + g[6 + j] + g[9 + j]);
    for (k = fem->el_f->IA[T]; k < fem->el_f->IA[T + 1]; k++) {
      F = fem->el_f->JA[k];
      if (sF[F] != 0.0) continue;
      INT q = fem->f_v->IA[F], ef[3], on[4] = {0, 0, 0, 0}, opp = -1;
      for (i = 0; i < 3; i++) {
        INT vf = fem->f_v->JA[q + i];
        for (j = 0; j < 4; j++)
          if (v[j] == vf) { ef[i] = j; on[j] = 1; }
      }
      for (j = 0; j < 4; j++) if (!on[j]) opp = j;
      /* det M, M[c][i] = d lambda_{ef[i]} / d x_c, as in rt0_basis() */
      REAL M[9];
      for (c = 0; c < 3; c++)
        for (i = 0; i < 3; i++) M[c * 3 + i] = g[ef[i] * 3 + c];
      REAL detM = M[0] * (M[4] * M[8] - M[5] * M[7]) - M[1] * (M[3] * M[8] - M[5] * M[6])
                + M[2] * (M[3] * M[7] - M[4] * M[6]);
      /* (x_F - x_opp) . n_F with x_F the centroid of F */
      REAL d = 0.0;
      for (c = 0; c < 3; c++) {
        REAL xF = (xv[ef[0] * 3 + c] + xv[ef[1] * 3 + c] + xv[ef[2] * 3 + c]) / 3.0;
        d += (xF - xv[opp * 3 + c]) * fem->f_norm[F * 3 + c];
      }
      sF[F] = (detM * d > 0.0) ? 1.0 : -1.0;
    }
  }
  return;
}
/***********************************************************************************************/

/***********************************************************************************************/
/*!
 * \fn void get_curl_NedtoRT(dCSRmat* Curl,scomplex* sc)
 *
 * \brief Computes Curl operator in 3D ONLY.
 *        Applying the resulting matrix computes the Curl of a Nedelec
 * approximation. Takes Edge (Nedelec) DOF vector to Face (RT) DOF vector
 *
 * \param Curl 	     dCSRmat matrix that takes the curl of a Nedelec
 * approximation
 * \param mesh         Mesh data
 *
 * \note This only makes sense in 3D and assuming lowest order elements
 *
 */
void get_curl_NedtoRT(dCSRmat* Curl, scomplex* sc) {
  sc_fem* fem = sc->fem;
  INT dim = sc->dim;
  INT i, j, k, s, col_a, nd1, nd2, nd3, rowa, rowb, jcntr;
  INT ndpf = sc->dim;
  INT mydim = sc->dim;
  INT nface = fem->nface;
  INT* inf = (INT*)calloc(ndpf, sizeof(INT));
  REAL vec1[3], vec2[3], vec3[3];
  REAL mydet;

  dCSRmat Ktmp;

  Ktmp.row = fem->f_ed->row;
  Ktmp.col = fem->f_ed->col;
  Ktmp.nnz = fem->f_ed->nnz;
  Ktmp.IA = (INT*)calloc(Ktmp.row + 1, sizeof(INT));
  Ktmp.JA = (INT*)calloc(Ktmp.nnz, sizeof(INT));
  Ktmp.val = (REAL*)calloc(Ktmp.nnz, sizeof(REAL));

  for (i = 0; i <= Ktmp.row; i++) {
    Ktmp.IA[i] = fem->f_ed->IA[i];
  }
  for (i = 0; i < Ktmp.nnz; i++) {
    Ktmp.JA[i] = fem->f_ed->JA[i];
  }

  // Get Kcurl -> if_ed,jf_ed, sign = sign(det(xi-xk,xj-xk,n_fijk))
  for (i = 0; i < nface; i++) {
    // Get Normal Vector
    vec3[0] = fem->f_norm[i * mydim];
    vec3[1] = fem->f_norm[i * mydim + 1];
    vec3[2] = fem->f_norm[i * mydim + 2];
    // Get nodes of Face
    rowa = fem->f_v->IA[i];
    rowb = fem->f_v->IA[i + 1];
    jcntr = 0;
    for (j = rowa; j < rowb; j++) {
      inf[jcntr] = fem->f_v->JA[j];
      jcntr++;
    }
    // Get edges of face
    rowa = fem->f_ed->IA[i];
    rowb = fem->f_ed->IA[i + 1];
    for (j = rowa; j < rowb; j++) {
      k = fem->f_ed->JA[j];
      // Get nodes of edge
      col_a = fem->ed_v->IA[k];
      nd1 = fem->ed_v->JA[col_a];
      nd2 = fem->ed_v->JA[col_a + 1];
      // Determine what other node on face is
      for (s = 0; s < ndpf; s++) {
        if (inf[s] != nd1 && inf[s] != nd2) {
          nd3 = inf[s];
        }
      }
      vec1[0] = sc->x[nd1 * dim] - sc->x[nd3 * dim];
      vec2[0] = sc->x[nd2 * dim] - sc->x[nd3 * dim];
      vec1[1] = sc->x[nd1 * dim + 1] - sc->x[nd3 * dim + 1];
      vec2[1] = sc->x[nd2 * dim + 1] - sc->x[nd3 * dim + 1];
      vec1[2] = sc->x[nd1 * dim + 2] - sc->x[nd3 * dim + 2];
      vec2[2] = sc->x[nd2 * dim + 2] - sc->x[nd3 * dim + 2];
      if (nd1 > nd2) {
        det3D(&mydet, vec2, vec1, vec3);
      } else {
        det3D(&mydet, vec1, vec2, vec3);
      }
      if (mydet > 0) {
        Ktmp.val[j] = 1;
      } else {
        Ktmp.val[j] = -1;
      }
    }
  }

  // K -> Df^(-1) K De; the rows (faces) are oriented as the RT0 basis of
  // rt0_basis() (sign sF), not by f_norm (ltz 20261103)
  REAL* sF = (REAL*)calloc(nface, sizeof(REAL));
  rt0_face_signs(sc, sF);
  for (i = 0; i < nface; i++) {
    rowa = fem->f_ed->IA[i];
    rowb = fem->f_ed->IA[i + 1];
    for (j = rowa; j < rowb; j++) {
      k = fem->f_ed->JA[j];
      Ktmp.val[j] =
          sF[i] * (1.0 / (fem->f_area[i])) * ((REAL)Ktmp.val[j]) * (fem->ed_len[k]);
    }
  }
  free(sF);

  *Curl = Ktmp;

  if (inf) free(inf);

  return;
}
/***********************************************************************************************/

/***********************************************************************************************/
/*!
 * \fn void get_div_RTtoL2(dCSRmat* Div,scomplex* sc)
 *
 * \brief Computes Divergence operator.
 *        Applying the resulting matrix computes the divergence of an RT
 * approximation. Takes Face (RT) DOF vector to Volume (L2) DOF vector. Ordering
 * determined by element to face map: orientation determined by normal vector of
 * face. Normal vectors point from lower number element to higher one or outward
 * from external boundary Entry gets positive 1 if normal is outward of element
 * and -1 if inward of element
 *
 * \param Div 	     dCSRmat matrix that takes the div of a RT approximation
 * \param mesh         Mesh data
 *
 * \note This only makes sense for lowest order elements...I think...and 2D or
 * 3D
 *
 */
void get_div_RTtoL2(dCSRmat* Div, scomplex* sc) {
  sc_fem* fem = sc->fem;
  INT i, j, rowa, rowb, rowc, rowd, face, elm1, elm2, elm_big, n_felm;
  INT nelm = fem->ns_leaf;
  REAL oneovervol = 0.0;
  REAL farea = 0.0;
  dCSRmat Dtmp;

  // We will need the face to element map as well
  // Each face will have two elements (or one if on boundary).
  iCSRmat f_el;
  icsr_trans(fem->el_f, &f_el);

  Dtmp.row = fem->el_f->row;
  Dtmp.col = fem->el_f->col;
  Dtmp.nnz = fem->el_f->nnz;
  Dtmp.IA = (INT*)calloc(Dtmp.row + 1, sizeof(INT));
  Dtmp.JA = (INT*)calloc(Dtmp.nnz, sizeof(INT));
  Dtmp.val = (REAL*)calloc(Dtmp.nnz, sizeof(REAL));

  for (i = 0; i <= nelm; i++) {
    Dtmp.IA[i] = fem->el_f->IA[i];
  }
  for (i = 0; i < Dtmp.nnz; i++) {
    Dtmp.JA[i] = fem->el_f->JA[i];
  }

  for (i = 0; i < nelm; i++) {
    oneovervol = 1.0 / (fem->el_vol[i]);
    // Get faces of element
    rowa = fem->el_f->IA[i];
    rowb = fem->el_f->IA[i + 1];
    for (j = rowa; j < rowb; j++) {
      face = fem->el_f->JA[j];
      farea = fem->f_area[face];
      // Get elements of face
      rowc = f_el.IA[face];
      rowd = f_el.IA[face + 1];
      n_felm = rowd - rowc;
      if (n_felm == 1)
        Dtmp.val[j] = farea * oneovervol;
      else if (n_felm == 2) {
        elm1 = f_el.JA[rowc];
        elm2 = f_el.JA[rowc + 1];
        elm_big = MAX(elm1, elm2);
        if (i == elm_big)
          Dtmp.val[j] = -farea * oneovervol;
        else
          Dtmp.val[j] = farea * oneovervol;
      } else {
        printf("something is wrong in the divergence operator\n");
        exit(-50);
      }
    }
  }

  *Div = Dtmp;

  return;
}
/***********************************************************************************************/

/***********************************************************************************************/
/*!
 * \fn void get_Pigrad_H1toNed(dCSRmat* Pgrad,scomplex* sc)
 *
 * \brief Computes Gradient operator into scalar components for HX
 * preconditioner. Ordering determined by edge to node map: bigger node is +1
 * smaller is -1
 *
 * \param Pgrad 	     dCSRmat matrix that takes the the \Pi for HX
 * preconditioner.
 * \param mesh         Mesh data
 *
 * \note This only makes sense in 2D or 3D and P1 elements.
 *       Also assumes shuffled ordering.
 *
 */
void get_Pigrad_H1toNed(dCSRmat* Pgrad, scomplex* sc) {
  sc_fem* fem = sc->fem;
  INT dim = sc->dim;
  INT i, j, k, rowa, cola;
  INT nedge = fem->nedge;
  REAL oneoverlen, xL, yL, zL;
  dCSRmat Ptmp;

  Ptmp.row = fem->ed_v->row;
  Ptmp.col = (fem->ed_v->col) * dim;
  Ptmp.nnz = (fem->ed_v->nnz) * dim;
  Ptmp.IA = (INT*)calloc(Ptmp.row + 1, sizeof(INT));
  Ptmp.JA = (INT*)calloc(Ptmp.nnz, sizeof(INT));
  Ptmp.val = (REAL*)calloc(Ptmp.nnz, sizeof(REAL));

  for (i = 0; i < nedge; i++) {
    oneoverlen = 1.0 / (fem->ed_len[i]);
    rowa = fem->ed_v->IA[i];
    Ptmp.IA[i] = rowa + i * (dim - 1) * 2;
    cola = Ptmp.IA[i];
    j = fem->ed_v->JA[rowa];
    k = fem->ed_v->JA[rowa + 1];
    if (j > k) {
      xL = 0.5 * oneoverlen * ((sc->x[j * dim]) - (sc->x[k * dim]));
      yL = 0.5 * oneoverlen * ((sc->x[j * dim + 1]) - (sc->x[k * dim + 1]));
      if (dim == 3)
        zL = 0.5 * oneoverlen * ((sc->x[j * dim + 2]) - (sc->x[k * dim + 2]));
    } else {
      xL = 0.5 * oneoverlen * ((sc->x[k * dim]) - (sc->x[j * dim]));
      yL = 0.5 * oneoverlen * ((sc->x[k * dim + 1]) - (sc->x[j * dim + 1]));
      if (dim == 3)
        zL = 0.5 * oneoverlen * ((sc->x[k * dim + 2]) - (sc->x[j * dim + 2]));
    }
    Ptmp.JA[cola] = j * dim;
    Ptmp.val[cola] = xL;
    Ptmp.JA[cola + dim] = k * dim;
    Ptmp.val[cola + dim] = xL;
    Ptmp.JA[cola + 1] = j * dim + 1;
    Ptmp.val[cola + 1] = yL;
    Ptmp.JA[cola + dim + 1] = k * dim + 1;
    Ptmp.val[cola + dim + 1] = yL;
    if (dim == 3) {
      Ptmp.JA[cola + 2] = j * dim + 2;
      Ptmp.val[cola + 2] = zL;
      Ptmp.JA[cola + dim + 2] = k * dim + 2;
      Ptmp.val[cola + dim + 2] = zL;
    }
  }
  Ptmp.IA[nedge] = Ptmp.nnz;  // it is this one for real.
  *Pgrad = Ptmp;

  return;
}
/***********************************************************************************************/

/***********************************************************************************************/
/*!
 * \fn void get_Pigrad_H1toRT( dCSRmat* Pdiv, dCSRmat* Pcurl, dCSRmat* Curl,
 * scomplex* sc)
 *
 * \brief Computes Raviart-Thomas interpolation operator for HX preconditioner
 *
 * \param Pgrad 	     dCSRmat matrix that takes the the \Pi for HX
 * preconditioner.
 * \param mesh         Mesh data
 *
 * \note This only makes sense in 2D or 3D and P1 elements.
 *       Also assumes shuffled ordering.
 *
 */
/***********************************************************************************************/
void get_Pigrad_H1toRT(dCSRmat* Pdiv, dCSRmat* Pcurl, dCSRmat* Curl,
                       scomplex* sc) {
  sc_fem* fem = sc->fem;
  INT dim = sc->dim;
  INT i, j, rowa, cola;
  INT v1, v2, v3;
  INT begin_row, end_row;
  INT nface = fem->nface;
  INT nedge = fem->nedge;

  REAL temp1;
  REAL temp2;
  REAL temp3;

  dCSRmat Ptmp;

  Ptmp.row = fem->f_v->row;
  Ptmp.col = (fem->f_v->col) * dim;
  Ptmp.nnz = (fem->f_v->nnz) * dim;
  Ptmp.IA = (INT*)calloc(Ptmp.row + 1, sizeof(INT));
  Ptmp.JA = (INT*)calloc(Ptmp.nnz, sizeof(INT));
  Ptmp.val = (REAL*)calloc(Ptmp.nnz, sizeof(REAL));

  // Need to get the f-th component of
  //    -Curl*Pcurl*(y,0,0)^T
  REAL* PcurlY = (REAL*)calloc(nedge, sizeof(REAL));
  REAL* PcurlZ = (REAL*)calloc(nedge, sizeof(REAL));
  REAL* PcurlX = (REAL*)calloc(nedge, sizeof(REAL));

  for (i = 0; i < nedge; i++) {
    rowa = fem->ed_v->IA[i];
    v1 = fem->ed_v->JA[rowa];
    v2 = fem->ed_v->JA[rowa + 1];
    cola = Pcurl->IA[i];
    PcurlY[i] = (sc->x[v1 * dim + 1]) * (Pcurl->val[cola]) +
                (sc->x[v2 * dim + 1]) * (Pcurl->val[cola + dim]);
    PcurlZ[i] = (sc->x[v1 * dim + 2]) * (Pcurl->val[cola + 1]) +
                (sc->x[v2 * dim + 2]) * (Pcurl->val[cola + dim + 1]);
    PcurlX[i] = (sc->x[v1 * dim]) * (Pcurl->val[cola + 2]) +
                (sc->x[v2 * dim]) * (Pcurl->val[cola + dim + 2]);

    //    // PiV1 * y
    //    cola = Pcurl->IA[i]-1;
    //    j = Pcurl->JA[cola+1]-1;
    //    k = Pcurl->JA[cola+dim+1]-1;
    //    PcurlY[i] = (sc->x[v1*dim+1])*(Pcurl->val[j]) +
    //    (sc->x[v2*dim+1])*(Pcurl->val[k]);
    //    // PiV2 * z
    //    cola = Pcurl->IA[i]-1;
    //    j = Pcurl->JA[cola+2]-1;
    //    k = Pcurl->JA[cola+dim+2]-1;
    //    PcurlZ[i] = (sc->x[v1*dim+2])*(Pcurl->val[j]) +
    //    (sc->x[v2*dim+2])*(Pcurl->val[k]);
    //    // PiV3 * x
    //    cola = Pcurl->IA[i]-1;
    //    j = Pcurl->JA[cola]-1;
    //    k = Pcurl->JA[cola+dim]-1;
    //    PcurlX[i] = (sc->x[v1*dim])*(Pcurl->val[j]) +
    //    (sc->x[v2*dim])*(Pcurl->val[k]);
  }

  REAL* sF = (REAL*)calloc(nface, sizeof(REAL));
  rt0_face_signs(sc, sF);
  for (i = 0; i < nface; i++) {
    temp1 = 0.0;
    temp2 = 0.0;
    temp3 = 0.0;
    // TODO: check if Curl and PcurlX is indexed correctly to do this.
    begin_row = Curl->IA[i];
    end_row = Curl->IA[i + 1];
    for (j = begin_row; j < end_row; j++) {
      temp1 += -(Curl->val[j]) * PcurlZ[Curl->JA[j]];
      temp2 += -(Curl->val[j]) * PcurlX[Curl->JA[j]];
      temp3 += -(Curl->val[j]) * PcurlY[Curl->JA[j]];
    }
    // divide by number of vertices per face
    temp1 = temp1 / 3;
    temp2 = temp2 / 3;
    temp3 = temp3 / 3;
    //    temp1 = temp1 / fem->f_area[i];
    //    temp2 = temp2 / fem->f_area[i];
    //    temp3 = temp3 / fem->f_area[i];

    // printf("F_norm(%f,%f,%f)\ttemp(%f,%f,%f)\n",fem->f_norm[i*dim],fem->f_norm[i*dim+1],fem->f_norm[i*dim+2],temp1,temp2,temp3);

    // temp1 = fem->f_area[i]*fem->f_norm[i*dim+0]/3;
    // temp2 = fem->f_area[i]*fem->f_norm[i*dim+1]/3;
    // temp3 = fem->f_area[i]*fem->f_norm[i*dim+2]/3;
    // mean normal component on the face, oriented as the RT0 basis of
    // rt0_basis() (sign sF), not by f_norm (ltz 20261103)
    temp1 = sF[i] * fem->f_norm[i * dim + 0] / 3;
    temp2 = sF[i] * fem->f_norm[i * dim + 1] / 3;
    temp3 = sF[i] * fem->f_norm[i * dim + 2] / 3;

    // Build Pdiv
    rowa = fem->f_v->IA[i];
    Ptmp.IA[i] = rowa + i * 3 * (dim - 1);
    cola = Ptmp.IA[i];

    v1 = fem->f_v->JA[rowa];
    v2 = fem->f_v->JA[rowa + 1];
    v3 = fem->f_v->JA[rowa + 2];

    Ptmp.JA[cola] = v1 * dim;
    Ptmp.val[cola] = temp1;
    Ptmp.JA[cola + dim] = v2 * dim;
    Ptmp.val[cola + dim] = temp1;
    Ptmp.JA[cola + 2 * dim] = v3 * dim;
    Ptmp.val[cola + 2 * dim] = temp1;

    Ptmp.JA[cola + 1] = v1 * dim + 1;
    Ptmp.val[cola + 1] = temp2;
    Ptmp.JA[cola + dim + 1] = v2 * dim + 1;
    Ptmp.val[cola + dim + 1] = temp2;
    Ptmp.JA[cola + 2 * dim + 1] = v3 * dim + 1;
    Ptmp.val[cola + 2 * dim + 1] = temp2;

    Ptmp.JA[cola + 2] = v1 * dim + 2;
    Ptmp.val[cola + 2] = temp3;
    Ptmp.JA[cola + dim + 2] = v2 * dim + 2;
    Ptmp.val[cola + dim + 2] = temp3;
    Ptmp.JA[cola + 2 * dim + 2] = v3 * dim + 2;
    Ptmp.val[cola + 2 * dim + 2] = temp3;
  }
  Ptmp.IA[nface] = Ptmp.nnz;

  *Pdiv = Ptmp;

  free(sF);
  free(PcurlY);
  free(PcurlZ);
  free(PcurlX);
}
/***********************************************************************************************/

/***********************************************************************************************/
/*!
 * \fn void get_rot_H1toRT_2D(dCSRmat* Curl, scomplex* sc)
 *
 * \brief Computes the rotated gradient (d/dy, -d/dx) from P1 to RT0 in 2D, for the
 * HX preconditioner. For the edge from a to b (order of fem->f_v, as in rt0_basis)
 * the dof is (phi(b)-phi(a))/|b-a|
 *
 * \param Curl 	     dCSRmat matrix (nface by number of vertices) (OUTPUT)
 * \param sc           Mesh data
 *
 * \note 2D and RT0 only
 *
 */
void get_rot_H1toRT_2D(dCSRmat* Curl, scomplex* sc) {
  sc_fem* fem = sc->fem;
  INT i, nface = fem->nface;
  *Curl = dcsr_create(nface, fem->f_v->col, 2 * nface);
  for (i = 0; i < nface; i++) {
    INT* v = fem->f_v->JA + fem->f_v->IA[i];
    REAL tx = sc->x[2 * v[1]] - sc->x[2 * v[0]];
    REAL ty = sc->x[2 * v[1] + 1] - sc->x[2 * v[0] + 1];
    REAL len = sqrt(tx * tx + ty * ty);
    Curl->IA[i + 1] = 2 * (i + 1);
    Curl->JA[2 * i] = v[0];
    Curl->val[2 * i] = -1.0 / len;
    Curl->JA[2 * i + 1] = v[1];
    Curl->val[2 * i + 1] = 1.0 / len;
  }
}
/***********************************************************************************************/

/***********************************************************************************************/
/*!
 * \fn void get_Pigrad_H1toRT_2D(dCSRmat* Pdiv, scomplex* sc)
 *
 * \brief Computes the interpolation from vector P1 to RT0 in 2D, for the HX
 * preconditioner. For the edge from a to b (order of fem->f_v, as in rt0_basis)
 * the dof is n.(u(a)+u(b))/2, with n = (t2,-t1) and t = (b-a)/|b-a|
 *
 * \param Pdiv 	     dCSRmat matrix (nface by 2*number of vertices) (OUTPUT);
 *                     component k at vertex j is column 2*j+k
 * \param sc           Mesh data
 *
 * \note 2D and RT0 only
 *
 */
void get_Pigrad_H1toRT_2D(dCSRmat* Pdiv, scomplex* sc) {
  sc_fem* fem = sc->fem;
  INT i, k, nface = fem->nface;
  *Pdiv = dcsr_create(nface, 2 * fem->f_v->col, 4 * nface);
  for (i = 0; i < nface; i++) {
    INT* v = fem->f_v->JA + fem->f_v->IA[i];
    REAL tx = sc->x[2 * v[1]] - sc->x[2 * v[0]];
    REAL ty = sc->x[2 * v[1] + 1] - sc->x[2 * v[0] + 1];
    REAL len = sqrt(tx * tx + ty * ty);
    Pdiv->IA[i + 1] = 4 * (i + 1);
    for (k = 0; k < 2; k++) {
      Pdiv->JA[4 * i + 2 * k] = 2 * v[k];
      Pdiv->val[4 * i + 2 * k] = 0.5 * ty / len;
      Pdiv->JA[4 * i + 2 * k + 1] = 2 * v[k] + 1;
      Pdiv->val[4 * i + 2 * k + 1] = -0.5 * tx / len;
    }
  }
}
/***********************************************************************************************/
/* ProjectOut_Grad removed — was unused */
/******************************************************************************/
/*!
 * \fn void fe_2ndderiv_interp_to_x(REAL* val, REAL* u_local, REAL* x,
 *       fe_local_data* fe_data, simplex_local_data* elm_data, INT space_index)
 *
 * \brief Interpolate the 2nd derivative of a P2 FE approximation at point x
 *        using the local-data interface (no scomplex dependency).
 *
 * \param u_local       Local solution values on element (for one space)
 * \param x             Coordinates where to evaluate
 * \param fe_data       Local FE data
 * \param elm_data      Local mesh data
 * \param space_index   Index of FE space
 *
 * \return val          2nd derivatives: uxx, uxy, uyy [, uxz, uyz, uzz]
 */
void fe_2ndderiv_interp_to_x(REAL* val, REAL* u_local, REAL* x,
    fe_local_data* fe_data, simplex_local_data* elm_data, INT space_index)
{
  INT dim = elm_data->dim;
  INT dof_per_elm = fe_data->n_dof_per_space[space_index];
  INT twoders = 3 * (dim - 1);

  REAL *p = (REAL *)calloc(dof_per_elm, sizeof(REAL));
  REAL *dp = (REAL *)calloc(dof_per_elm * dim, sizeof(REAL));
  REAL *ddp = (REAL *)calloc(twoders * dof_per_elm, sizeof(REAL));

  /* Call P2_basis_2der_xv with vertex coordinates from elm_data */
  P2_basis_2der_xv(p, dp, ddp, x, elm_data->xv, dim);

  for (INT j = 0; j < twoders; j++) {
    val[j] = 0.0;
    for (INT k = 0; k < dof_per_elm; k++)
      val[j] += u_local[k] * ddp[k * twoders + j];
  }

  free(p); free(dp); free(ddp);
}
/******************************************************************************/
