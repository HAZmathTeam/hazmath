/*! \file examples/eafe_conv_diff/functions_eafe_conv_diff.h
 *
 *  Created by Ludmil Zikatanov on 20261130 (with AI assistance, Claude
 *  Opus 5.5, Anthropic), from examples/elliptic_p1/functions_elliptic_p1.h.
 *
 * \brief Coefficients of the convection-diffusion problem of J. Xu and
 *        L. Zikatanov, Math. Comp. 68 (1999) 1429--1446, (3.1):
 *
 *            -div(alpha grad u + beta u) = f in (0,1)^dim, u = g on the boundary.
 *
 *        The flow direction is -beta. Test problems (eafe_problem):
 *          1: beta = -b (cos 30deg, sin 30deg, 0, ...), constant;
 *          2: beta = -b (cos 45deg, sin 45deg, 0, ...), constant;
 *          3: beta = -b (-(x_2 - 1/2), x_1 - 1/2, 0, ...), rotating flow
 *             (closed streamlines: cycles in the dominant direction graph);
 *        alpha = 1, b = eafe_b (default 1e3), f = 1, g = 0.
 *
 *        Problems of H. Kim, J. Xu and L. Zikatanov, Numer. Linear
 *        Algebra Appl. 10 (2003) 181--195, Section 5 (2D, g = 0):
 *          11-14: cases A-D of Table 1, beta = (2 - 2xy, 5 e^y cos 3 pi x),
 *                 f = 10 (x - cos 2 pi y); alpha: A 1e-3; B 1e-6;
 *                 C 1e-3 in Omega_0, 1e-6 outside; D 1 in Omega_0, 1e-6
 *                 outside;
 *        and of H. Kim, J. Xu and L. Zikatanov, Adv. Comput. Math. 20
 *        (2004) 385--399, Section 4 (2D, f = 1, g = 0):
 *          21: Example 4.1, alpha = 1e-2,
 *              beta = (4x^2 - y^2 - 4y, 10 (2x - y) sin 8(x - y));
 *          22: Example 4.2, alpha = 1e-3, beta as in 21;
 *          23: Example 4.3, alpha = 1 (x <= 1/2), 1e-1 (x > 1/2),
 *              beta = (-10 (x^2 - y), 50 cos 5 pi xy) in Omega_0,
 *                     (-400 y, -7 x) outside;
 *          24: Example 4.4, alpha = 1,
 *              beta = ((x^2 - 2y) y^2, 1000 (e^x + 2y)) in Omega_0,
 *                     (2000 cos 2 pi xy, 2x sin 8(x - y)) outside;
 *        Omega_0 = disk of radius 1/3 centered at (1/2, 1/2).
 *          31: problem 3 (rotating flow, b = eafe_b) on the unit cube,
 *              dim = 3, compared like 11-24.
 *        All coefficients agree with the Fortran code of H. Kim and
 *        L. Zikatanov (hwanho/prgrm/conv/func.f, func2.f: eps cases
 *        20, 30, 80, 90; beta cases 20, 90, 100; rhs cases 10, 60).
 *        The load vector uses the lumped mass matrix.
 */

static INT  eafe_problem = 1;    /* test problem, set in main() */
static REAL eafe_b = 1e3;        /* |beta| scale (problems 1-3), set in main() */

/* Omega_0 of KXZ 2003, 2004: (x - 1/2)^2 + (y - 1/2)^2 <= 1/9 in the
   papers; 0.1111 as in the Fortran code of H. Kim and L. Zikatanov
   (func.f, func2.f), which produced the papers' tables */
static INT eafe_in_omega0(const REAL* x) {
  return ((x[0] - 0.5e0) * (x[0] - 0.5e0) + (x[1] - 0.5e0) * (x[1] - 0.5e0) <= 0.1111e0);
}
/*====================================================================*/
void diffusion(REAL* val, REAL* x, const REAL time, const INT dim, void* param) {
  // diffusion coefficient alpha
  switch (eafe_problem) {
  case 11: val[0] = 1e-3; break;
  case 12: val[0] = 1e-6; break;
  case 13: val[0] = eafe_in_omega0(x) ? 1e-3 : 1e-6; break;
  case 14: val[0] = eafe_in_omega0(x) ? 1e0 : 1e-6; break;
  case 21: val[0] = 1e-2; break;
  case 22: val[0] = 1e-3; break;
  case 23: val[0] = (x[0] <= 0.5e0) ? 1e0 : 1e-1; break;
  default: val[0] = 1e0; break;
  }
  return;
}
/*====================================================================*/
void advection(REAL* val, REAL* x, const REAL time, const INT dim, void* param) {
  // convection coefficient beta (vector valued); the flow is along -beta
  REAL ang;
  memset(val, 0, dim * sizeof(REAL));
  const REAL xx = x[0], yy = x[1];
  switch (eafe_problem) {
  case 11: case 12: case 13: case 14:
    val[0] = 2e0 - 2e0 * xx * yy;
    val[1] = 5e0 * exp(yy) * cos(3e0 * M_PI * xx);
    break;
  case 21: case 22:
    val[0] = 4e0 * xx * xx - yy * yy - 4e0 * yy;
    val[1] = 10e0 * (2e0 * xx - yy) * sin(8e0 * (xx - yy));
    break;
  case 23:
    if (eafe_in_omega0(x)) {
      val[0] = -10e0 * (xx * xx - yy);
      val[1] = 50e0 * cos(5e0 * M_PI * xx * yy);
    } else {
      val[0] = -400e0 * yy;
      val[1] = -7e0 * xx;
    }
    break;
  case 24:
    if (eafe_in_omega0(x)) {
      val[0] = (xx * xx - 2e0 * yy) * yy * yy;
      val[1] = 1000e0 * (exp(xx) + 2e0 * yy);
    } else {
      val[0] = 2000e0 * cos(2e0 * M_PI * xx * yy);
      val[1] = 2e0 * xx * sin(8e0 * (xx - yy));
    }
    break;
  case 3: case 31:
    val[0] = -eafe_b * (-(x[1] - 0.5e0));
    val[1] = -eafe_b * (x[0] - 0.5e0);
    break;
  case 2:
    ang = M_PI / 4e0;
    val[0] = -eafe_b * cos(ang);
    val[1] = -eafe_b * sin(ang);
    break;
  default:
    ang = M_PI / 6e0;
    val[0] = -eafe_b * cos(ang);
    val[1] = -eafe_b * sin(ang);
    break;
  }
  return;
}
/*====================================================================*/
void rhs_pde(REAL* val, REAL* x, REAL time, const INT dim, void* param) {
  // right hand side f of the PDE
  if (eafe_problem >= 11 && eafe_problem <= 14)
    val[0] = 10e0 * (x[0] - cos(2e0 * M_PI * x[1]));   // KXZ 2003
  else
    val[0] = 1e0;
}
/*====================================================================*/
void rhs_essential_bc(REAL* val, REAL* x, REAL time, const INT dim, void* param) {
  // Dirichlet boundary data g
  val[0] = 0e0;
}
