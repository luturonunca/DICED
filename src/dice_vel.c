/*-----------------------------------------------------------------------------
  /
  / Filename: dice_vel.c
  / Author: Valentin Perret
  / Author's email: perret.valentin@gmail.com
  / Description: DICE creates galaxies.
  /
  /	       DICE uses the GNU Scientific Library (GSL). You can
  /	       download the GSL source code from:
  /
  /		http://www.gnu.org/software/gsl
  /
  /	       or replace it with another math library.
  /
  / Copyright Information:
  /
  / Copyright (c) 2014       Valentin Perret
  /
  / This program is free software; you can redistribute it and/or modify
  / it under the terms of the GNU General Public License as published by
  / the Free Software Foundation; either version 2 of the License, or
  / (at your option) any later version.
  /
  / This program is distributed in the hope that it will be useful,
  / but WITHOUT ANY WARRANTY; without even the implied warranty of
  / MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  / GNU General Public License for more details.
  /
  / You should have received a copy of the GNU General Public License
  / along with this program; if not, write to the Free Software
  / Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
  /
  / The license is also available at:
  /
  /		http://www.gnu.org/copyleft/gpl.html .
  /
  / Date: September 2015
  /
  */

#include "dice.h"

// This function calculates the 1D velocity moment at a given spherical radius
double v2a_r_1D_func(galaxy *gal, gsl_integration_workspace *w, int component) {

  int status, tid;
  double integral, error, v2a_r, rho, infinity, u, r_sph;
  size_t neval;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  gsl_function F;

  F.function = &dv2a_r_1D_func;
  F.params = gal;

  gal->selected_comp[tid] = component;
  infinity = 10. * gal->comp_cut[gal->selected_comp[tid]];
  // gsl_integration_qag(&F,fabs(gal->r_sph[gal->index[tid]]),fabs(gal->r_sph[gal->index[tid]])+infinity,epsabs,epsrel,AllVars.GslWorkspaceSize,key,w,&integral,&error);
  gsl_integration_qng(&F, fabs(gal->r_sph[gal->index[tid]]),
                      fabs(gal->r_sph[gal->index[tid]]) + infinity, epsabs,
                      epsrel, &integral, &error, &neval);

  rho = density_functions_pool(
      gal, gal->r_cyl[gal->index[tid]], gal->theta_cyl[gal->index[tid]],
      gal->z[gal->index[tid]], 0, gal->comp_model[gal->selected_comp[tid]],
      gal->selected_comp[tid]);
  r_sph = gal->r_sph[gal->index[tid]];

  switch (gal->comp_jeans_anisotropy_model[gal->selected_comp[tid]]) {
  case 0:
    // Beta = 0
    u = 1.0;
    break;
  case 1:
    // Beta = 1
    u = (r_sph, 2.0);
    break;
  case 2:
    // Separable differential equation term using Hansen & Moore 2006 definition
    // for the anisotropy parameter beta = -0.15-0.2*dln(rho)/dln(r)
    u = pow(r_sph, -0.3) * pow(rho, -0.4);
    break;
  }
  v2a_r = integral / (rho * u);
  v2a_r = v2a_r > 0. ? v2a_r : 0.;

  return v2a_r;
}

// This is the integrand for the previous function. It is setup to work with
// the GSL_qags structures.
static double dv2a_r_1D_func(double r_sph, void *params) {

  double integrand, r_cyl, z, theta_cyl, rho1, rho2, u;
  int tid;
  galaxy *gal = (galaxy *)params;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  theta_cyl = gal->theta_cyl[gal->index[tid]];
  z = cos(gal->phi_sph[gal->index[tid]]) * r_sph;
  r_cyl = sqrt(r_sph * r_sph - z * z);

  rho1 = density_functions_pool(
      gal, r_cyl, theta_cyl, z,
      gal->comp_jeans_mass_cut[gal->selected_comp[tid]],
      gal->comp_model[gal->selected_comp[tid]], gal->selected_comp[tid]);
  rho2 = density_functions_pool(gal, r_cyl, theta_cyl, z, 0,
                                gal->comp_model[gal->selected_comp[tid]],
                                gal->selected_comp[tid]);

  switch (gal->comp_jeans_anisotropy_model[gal->selected_comp[tid]]) {
  case 0:
    // Beta = 0
    u = 1.0;
    break;
  case 1:
    // Beta = 1
    u = (r_sph, 2.0);
    break;
  case 2:
    // Separable differential equation term using Hansen & Moore 2006 definition
    // for the anisotropy parameter beta = -0.15-0.2*dln(rho)/dln(r)
    u = pow(r_sph, -0.3) * pow(rho2, -0.4);
    break;
  }
  integrand = u * rho1 * galaxy_rsphforce_func(gal, r_sph);

  return integrand;
}

// This function calculates the z-axis velocity moment at a given radius
double v2a_r_2D_func(galaxy *gal, gsl_integration_workspace *w, int component) {

  int status, tid, save;
  double integral, error, res, rho, infinity, v2a_r;
  size_t neval, limit;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  gsl_function F;
  F.function = &dv2a_r_2D_func;
  F.params = gal;
  gal->selected_comp[tid] = component;

  // Dispersion from Jeans equation
  infinity = gal->comp_cut[gal->selected_comp[tid]];
  switch (AllVars.GslIntegrationScheme) {
  case 1:
    gsl_integration_qag(&F, fabs(gal->z[gal->index[tid]]),
                        fabs(gal->z[gal->index[tid]]) + infinity, epsabs,
                        epsrel, AllVars.GslWorkspaceSize, key, w, &integral,
                        &error);
    break;
  case 2:
    gsl_integration_qagiu(&F, fabs(gal->z[gal->index[tid]]), epsabs, epsrel,
                          AllVars.GslWorkspaceSize, w, &integral, &error);
    break;
  case 3:
    gsl_integration_qng(&F, fabs(gal->z[gal->index[tid]]),
                        fabs(gal->z[gal->index[tid]]) + infinity, epsabs,
                        epsrel, &integral, &error, &neval);
    break;
  default:
    fprintf(stderr, "[Error] gsl_integration_scheme=%d is not a valid value\n",
            AllVars.GslIntegrationScheme);
    exit(0);
  }
  rho = density_functions_pool(
      gal, gal->r_cyl[gal->index[tid]], gal->theta_cyl[gal->index[tid]],
      gal->z[gal->index[tid]], 0, gal->comp_model[gal->selected_comp[tid]],
      gal->selected_comp[tid]);
  v2a_r = integral / rho;
  v2a_r = (v2a_r > 0. ? v2a_r : 0.);

  return v2a_r;
}

// This is the integrand for the previous function. It is setup to work with
// the GSL_qags structures.
static double dv2a_r_2D_func(double z, void *params) {

  double integrand, radius, theta, rho;
  int tid;

  galaxy *gal = (galaxy *)params;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  radius = gal->r_cyl[gal->index[tid]];
  theta = gal->theta_cyl[gal->index[tid]];

  rho = density_functions_pool(
      gal, radius, theta, z, gal->comp_jeans_mass_cut[gal->selected_comp[tid]],
      gal->comp_model[gal->selected_comp[tid]], gal->selected_comp[tid]);

  integrand = rho * galaxy_zforce_func(gal, z);

  return integrand;
}

// This function calculates PART of the phi axis velocity moment. In
// particular, it calculates the derivative of the radial velocity
// moment, which is equal to the z-axis velocity moment.
double v2a_theta_2D_func(galaxy *gal, double radius, double v2a_r, double v_c,
                         int component) {

  double z, theta, h, v2a_theta, rho, abserr;
  double derivative, x, y;
  int tid;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  z = gal->z[gal->index[tid]];
  x = radius * cos(gal->theta_cyl[gal->index[tid]]);
  y = radius * sin(gal->theta_cyl[gal->index[tid]]);
  // Set the derivative stepsize.
  h = get_h_value(gal, x, y, gal->z[gal->index[tid]], 0, 0);
  theta = gal->theta_cyl[gal->index[tid]];
  gal->selected_comp[tid] = component;
  derivative = deriv_central2(gal, radius, h, rho_v2a_r_2D_func);
  rho = density_functions_pool(gal, radius, gal->theta_cyl[gal->index[tid]], z,
                               0, gal->comp_model[component], component);
  v2a_theta = derivative * radius / rho + v2a_r + pow(v_c, 2.0);
  // Reject complex values values
  v2a_theta = v2a_theta < 0. ? 0. : v2a_theta;

  return v2a_theta;
}

// Function which should be derivated to obtain the phi axis velocity moment
// Take a look to the part of the documentation explaining the velocity
// dispersion computation
double rho_v2a_r_2D_func(double radius, void *params) {

  galaxy *gal = (galaxy *)params;
  double rho, v2a_r;
  double save1;
  int tid;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  rho = density_functions_pool(
      gal, radius, gal->theta_cyl[gal->index[tid]], gal->z[gal->index[tid]],
      gal->comp_jeans_mass_cut[gal->selected_comp[tid]],
      gal->comp_model[gal->selected_comp[tid]], gal->selected_comp[tid]);
  save1 = gal->r_cyl[gal->index[tid]];
  gal->r_cyl[gal->index[tid]] = radius;
  v2a_r = v2a_r_2D_func(gal, w[tid], gal->selected_comp[tid]);
  gal->r_cyl[gal->index[tid]] = save1;

  return rho * v2a_r;
}

// This function calculates the r-axis velocity moment at a given radius
double v2a_r_3D_func(galaxy *gal) {

  int tid;
  double v2a_r;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  v2a_r =
      get_jeans_3D_cic(gal, fabs(gal->r_cyl[gal->index[tid]]),
                       fabs(gal->z[gal->index[tid]]), gal->vr2_tilted_mixed);

  return v2a_r;
}

// This function calculates the z-axis velocity moment at a given radius
double v2a_z_3D_func(galaxy *gal) {

  int tid;
  double v2a_z;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  v2a_z =
      get_jeans_3D_cic(gal, fabs(gal->r_cyl[gal->index[tid]]),
                       fabs(gal->z[gal->index[tid]]), gal->vz2_tilted_mixed);

  return v2a_z;
}

//
double v2a_theta_3D_func(galaxy *gal) {

  double z, theta, v2a_theta;
  int tid;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  v2a_theta =
      get_jeans_3D_cic(gal, fabs(gal->r_cyl[gal->index[tid]]),
                       fabs(gal->z[gal->index[tid]]), gal->vtheta2_mixed);

  return v2a_theta;
}

// This function solves the Jeans PDE using the method of lines (Yurin 2014)
void fill_jeans_3D_grid(galaxy *gal, int component) {
  int i, j, k, n, nsteps, tid;
  double *qprev, alpha, h1, h2, r1, r2, dr, z1, z2, z, dz, rho, rho1, rho2, p,
      f, dqdr;
  double rmin, fac, save1, save2, save3, save4, save5;
  double vrvz, vr2, vr2_tilted, vz2_tilted;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  if (!(qprev = calloc(gal->ngrid_jeans[0], sizeof(double *)))) {
    fprintf(stderr, "[Error] Unable to create vz mixed temporary array.\n");
    return;
  }

  nsteps = 100;
  gal->index[tid] = 0;
  save1 = gal->z[gal->index[tid]];
  save2 = gal->theta_cyl[gal->index[tid]];
  save3 = gal->r_cyl[gal->index[tid]];
  save4 = gal->x[gal->index[tid]];
  save5 = gal->y[gal->index[tid]];
  gal->z[gal->index[tid]] = 0.;
  gal->theta_cyl[gal->index[tid]] = 0.;

  for (k = gal->ngrid_jeans[0] - 1; k >= 0; k--) {
    if (k == gal->ngrid_jeans[0] - 1) {
      for (j = 0; j < gal->ngrid_jeans[1]; j++) {
        gal->vz2_tilted_mixed[k][j] = 0.;
      }
    } else {
      z1 = ((double)(k + 1) + 0.5) * gal->dx_jeans;
      z2 = ((double)k + 0.5) * gal->dx_jeans;
      dz = z2 - z1;
      for (j = 0; j < gal->ngrid_jeans[1]; j++) {
        qprev[j] = gal->vz2_tilted_mixed[k + 1][j];
      }
      for (n = 0; n < nsteps; n++) {
        z = z1 + (dz / nsteps) * n;
        for (j = 0; j < gal->ngrid_jeans[1]; j++) {
          r1 = ((double)j + 0.5) * gal->dx_jeans;
          gal->r_cyl[gal->index[tid]] = r1;
          gal->x[gal->index[tid]] = gal->r_cyl[gal->index[tid]] *
                                    cos(gal->theta_cyl[gal->index[tid]]);
          gal->y[gal->index[tid]] = gal->r_cyl[gal->index[tid]] *
                                    sin(gal->theta_cyl[gal->index[tid]]);
          gal->z[gal->index[tid]] = z;

          h1 = jeans_3D_h_func(gal, r1, z, component);
          rho = density_functions_pool(gal, r1, 0., z,
                                       gal->comp_jeans_mass_cut[component],
                                       gal->comp_model[component], component);
          p = rho * galaxy_zforce_func(gal, z);

          if (j == gal->ngrid_jeans[1] - 1) {
            dqdr = 0.;
          } else {
            r2 = ((double)(j + 1) + 0.5) * gal->dx_jeans;
            h2 = jeans_3D_h_func(gal, r2, z, component);
            dr = r2 - r1;
            dqdr =
                (h2 * qprev[j + 1] - h1 * qprev[j]) / dr + qprev[j] * h1 / r1;
          }
          gal->vz2_tilted_mixed[k][j] = qprev[j] + (-p - dqdr) * (dz / nsteps);
        }
        for (j = 0; j < gal->ngrid_jeans[1]; j++)
          qprev[j] = gal->vz2_tilted_mixed[k][j];
      }
    }
  }

  for (k = 0; k < gal->ngrid_jeans[0]; k++) {
    for (j = 0; j < gal->ngrid_jeans[1]; j++) {
      r1 = ((double)j + 0.5) * gal->dx_jeans;
      z1 = ((double)k + 0.5) * gal->dx_jeans;
      alpha = atan2(z1, r1);
      f = gal->comp_jeans_f_sigma[component];
      h1 = jeans_3D_h_func(gal, r1, z1, component);
      gal->r_cyl[gal->index[tid]] = r1;
      gal->x[gal->index[tid]] =
          gal->r_cyl[gal->index[tid]] * cos(gal->theta_cyl[gal->index[tid]]);
      gal->y[gal->index[tid]] =
          gal->r_cyl[gal->index[tid]] * sin(gal->theta_cyl[gal->index[tid]]);
      gal->z[gal->index[tid]] = z1;
      rho = density_functions_pool(gal, r1, 0., z1,
                                   gal->comp_jeans_mass_cut[component],
                                   gal->comp_model[component], component);
      // sigma_z^2
      gal->vz2_tilted_mixed[k][j] =
          rho > 0. ? gal->vz2_tilted_mixed[k][j] / rho : 0.;
      // <v_z.v_r>
      vrvz = h1 * gal->vz2_tilted_mixed[k][j];
      // sigma_r^2
      vr2 = (2.0 * h1 / tan(2.0 * alpha) + 1.0) * gal->vz2_tilted_mixed[k][j];
      // <v_r^2>
      vr2_tilted = vr2 * pow(cos(alpha), 2) +
                   2 * vrvz * sin(alpha) * cos(alpha) +
                   gal->vz2_tilted_mixed[k][j] * pow(sin(alpha), 2);
      // <v_z^2>
      vz2_tilted = vr2 * pow(sin(alpha), 2) -
                   2 * vrvz * sin(alpha) * cos(alpha) +
                   gal->vz2_tilted_mixed[k][j] * pow(cos(alpha), 2);
      gal->vz2_tilted_mixed[k][j] = vz2_tilted;
      gal->vr2_tilted_mixed[k][j] = vr2_tilted;
    }
  }
  for (k = gal->ngrid_jeans[0] - 1; k >= 0; k--) {
    for (j = 0; j < gal->ngrid_jeans[1]; j++) {
      r1 = ((double)j + 0.5) * gal->dx_jeans;
      z1 = ((double)k + 0.5) * gal->dx_jeans;
      gal->r_cyl[gal->index[tid]] = r1;
      gal->x[gal->index[tid]] =
          gal->r_cyl[gal->index[tid]] * cos(gal->theta_cyl[gal->index[tid]]);
      gal->y[gal->index[tid]] =
          gal->r_cyl[gal->index[tid]] * sin(gal->theta_cyl[gal->index[tid]]);
      gal->z[gal->index[tid]] = z1;

      double fz = galaxy_rforce_func(gal, z);
      rho1 = density_functions_pool(gal, r1, 0., z1,
                                    gal->comp_jeans_mass_cut[component],
                                    gal->comp_model[component], component);

      int j2;
      if (j < gal->ngrid_jeans[1] - 2) {
        r2 = ((double)(j + 1) + 0.5) * gal->dx_jeans;
        j2 = j + 1;
      } else {
        r2 = ((double)(j - 1) + 0.5) * gal->dx_jeans;
        j2 = j - 1;
      }
      rho2 = density_functions_pool(gal, r2, 0., z1,
                                    gal->comp_jeans_mass_cut[component],
                                    gal->comp_model[component], component);
      double vtheta2 = 0.;
      if (rho1 > 0.) {
        vtheta2 = gal->vr2_tilted_mixed[k][j] + r1 * fz +
                  r1 / rho1 *
                      (rho2 * gal->vr2_tilted_mixed[k][j2] -
                       rho1 * gal->vr2_tilted_mixed[k][j]) /
                      (r2 - r1) +
                  r1 / rho1 *
                      (rho2 * jeans_3D_h_func(gal, r2, z, component) *
                           gal->vz2_tilted_mixed[k][j2] -
                       rho1 * jeans_3D_h_func(gal, r1, z1, component) *
                           gal->vz2_tilted_mixed[k][j]) /
                      (r2 - r1);
      }
      if (vtheta2 > 0) {
        gal->vtheta2_mixed[k][j] = vtheta2;
      } else {
        gal->vtheta2_mixed[k][j] = 0.;
      }
    }
  }
  gal->z[gal->index[tid]] = save1;
  gal->theta_cyl[gal->index[tid]] = save2;
  gal->r_cyl[gal->index[tid]] = save3;
  gal->x[gal->index[tid]] = save4;
  gal->y[gal->index[tid]] = save5;

  return;
}

double jeans_3D_h_func(galaxy *gal, double r, double z, int component) {
  double f, alpha, h;
  int tid;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  alpha = atan2(z, r);
  f = gal->comp_jeans_f_sigma[component];
  h = ((f - 1.0) / 2.0 * tan(2 * alpha)) /
      (pow(cos(alpha), 2) - f * pow(sin(alpha), 2) +
       (1.0 + f) / 2.0 * sin(2 * alpha) * tan(2 * alpha));

  return h;
}

double get_jeans_3D_cic(galaxy *gal, double r, double z, double **array) {
  int node_r, node_z;
  double rtemp, ztemp, v1, v2, v3, v4, v_interp;
  double dr, dz, tr, tz;

  rtemp = r / gal->dx_jeans;
  ztemp = z / gal->dx_jeans;
  // Determine the parent node.
  node_r = floor(rtemp);
  node_z = floor(ztemp);

  if (node_r >= 0 && node_r < gal->ngrid_jeans[0] - 1 && node_z >= 0 &&
      node_z < gal->ngrid_jeans[1] - 1) {
    // Interpolation function to compute the potential.
    v1 = array[node_z][node_r];
    v2 = array[node_z + 1][node_r];
    v3 = array[node_z][node_r + 1];
    v4 = array[node_z + 1][node_r + 1];
    // CIC fractions
    dr = 1.0 - (rtemp - (double)node_r);
    dz = 1.0 - (ztemp - (double)node_z);
    tr = 1.0 - dr;
    tz = 1.0 - dz;
    // Return the interpolated potential.
    v_interp = dr * dz * v1 + dr * tz * v2 + tr * dz * v3 + tr * tz * v4;
  } else {
    v_interp = 0.;
  }

  return v_interp;
}

// Derivative on a non-uniform grid, as numpy.gradient (edge_order=1)
static void eddington_gradient(double *f, double *x, double *df, int n) {
  int k;
  double h1, h2;

  df[0] = (f[1] - f[0]) / (x[1] - x[0]);
  df[n - 1] = (f[n - 1] - f[n - 2]) / (x[n - 1] - x[n - 2]);
  for (k = 1; k < n - 1; k++) {
    h1 = x[k] - x[k - 1];
    h2 = x[k + 1] - x[k];
    df[k] = -h2 / (h1 * (h1 + h2)) * f[k - 1] + (h2 - h1) / (h1 * h2) * f[k] +
            h1 / (h2 * (h1 + h2)) * f[k + 1];
  }
}

// This function tabulates f1(Q) of a Cuddeford (1991) model of a spherical
// component, f(E, L) = L^(-2 beta0) f1(Q) with Q = E - L^2 / (2 ra^2) (ra = 0:
// no anisotropy radius, constant beta0), on Q = (m + 1) * eddington_de in the
// potential eddington_psi. With rho~ = (1 + r^2 / ra^2) r^(2 beta0) rho and
// p = 3/2 - beta0, f1 = D^p rho~ / (A Gamma(p)), A = 2^(3/2 - beta0) pi^(3/2)
// Gamma(1 - beta0) / Gamma(3/2 - beta0): n = ceil(p) derivatives of rho~ with
// respect to psi, then an Abel-type integral with kernel (Q - psi)^(mu - 1),
// mu = n - p. beta0 = 0, ra = 0 is Eddington's formula (Binney & Tremaine
// 2008, eq. 4.46b). f1 < 0 at the most-bound 1 per cent is set to 0 (counted
// in the return value); e_neg is the first Q with f1 < 0 elsewhere (0 if
// none), [e_lo, e_hi] the range where f1 drops with binding energy (0 if none).
static int eddington_table(galaxy *gal, double *rad, double *nu, double beta0,
                           double ra, double *df, double *e_neg, double *e_lo,
                           double *e_hi) {
  int k, m, n, nbin, nneg;
  double e, a, b, wa, wb, ga, s, f, mu, norm, w;
  double *d, *dd;

  nbin = EDDINGTON_NBIN;
  d = calloc(nbin, sizeof(double));
  dd = calloc(nbin, sizeof(double));
  if (!d || !dd) {
    fprintf(stderr, "[Error] Unable to allocate Eddington arrays\n");
    exit(0);
  }

  n = (int)ceil(1.5 - beta0 - 1e-12);
  mu = n - (1.5 - beta0);
  for (k = 0; k < nbin; k++) {
    w = 1.0;
    if (ra > 0.)
      w += rad[k] * rad[k] / (ra * ra);
    d[k] = w * pow(rad[k], 2.0 * beta0) * nu[k];
  }
  for (m = 0; m < n; m++) {
    eddington_gradient(d, gal->eddington_psi, dd, nbin);
    for (k = 0; k < nbin; k++)
      d[k] = dd[k];
  }
  norm = pow(2.0, 1.5 - beta0) * pow(pi, 1.5) * tgamma(1.0 - beta0);
  if (mu > 0.)
    norm *= tgamma(mu);

  nneg = 0;
  *e_neg = 0.;
  for (m = 0; m < nbin; m++) {
    e = (m + 1) * gal->eddington_de;
    if (beta0 == 0. && ra == 0.) {
      // f(E) = 1/(sqrt(8) pi^2) int_0^E d2nu/dpsi2 dpsi / sqrt(E - psi),
      // with d2nu/dpsi2 linear between grid points: the integral is exact on
      // each segment, and constant below the outermost psi (as numpy.interp)
      b = min(e, gal->eddington_psi[nbin - 1]);
      f = 2.0 * d[nbin - 1] * (sqrt(e) - sqrt(e - b));
      for (k = nbin - 1; k > 0 && gal->eddington_psi[k] < e; k--) {
        a = gal->eddington_psi[k];
        b = min(gal->eddington_psi[k - 1], e);
        s = (d[k - 1] - d[k]) /
            (gal->eddington_psi[k - 1] - gal->eddington_psi[k]);
        ga = d[k] + s * (e - a);
        wa = e - a;
        wb = e - b;
        f += 2.0 * ga * (sqrt(wa) - sqrt(wb)) -
             (2.0 / 3.0) * s * (pow(wa, 1.5) - pow(wb, 1.5));
      }
      f = f / (sqrt(8.0) * pi * pi);
    } else if (mu == 0.) {
      // Integer p: f1 is the n-th derivative itself, at psi = Q
      if (e <= gal->eddington_psi[nbin - 1]) {
        f = d[nbin - 1];
      } else if (e >= gal->eddington_psi[0]) {
        f = d[0];
      } else {
        for (k = nbin - 1; gal->eddington_psi[k - 1] < e; k--)
          ;
        f = d[k] + (d[k - 1] - d[k]) * (e - gal->eddington_psi[k]) /
                       (gal->eddington_psi[k - 1] - gal->eddington_psi[k]);
      }
      f = f / norm;
    } else {
      // Same segment-exact integral as above, with kernel (Q - psi)^(mu - 1)
      b = min(e, gal->eddington_psi[nbin - 1]);
      f = d[nbin - 1] * (pow(e, mu) - pow(e - b, mu)) / mu;
      for (k = nbin - 1; k > 0 && gal->eddington_psi[k] < e; k--) {
        a = gal->eddington_psi[k];
        b = min(gal->eddington_psi[k - 1], e);
        s = (d[k - 1] - d[k]) /
            (gal->eddington_psi[k - 1] - gal->eddington_psi[k]);
        ga = d[k] + s * (e - a);
        wa = e - a;
        wb = e - b;
        f += ga * (pow(wa, mu) - pow(wb, mu)) / mu -
             s * (pow(wa, mu + 1.0) - pow(wb, mu + 1.0)) / (mu + 1.0);
      }
      f = f / norm;
    }
    df[m] = f;
    if (df[m] < 0.) {
      // Finite-difference noise at the inner grid edge, carrying no mass
      if (e > 0.99 * gal->eddington_psi[0]) {
        df[m] = 0.;
        nneg++;
      } else if (*e_neg == 0.) {
        *e_neg = e;
      }
    }
  }

  // Antonov: stability is only guaranteed if f increases monotonically with
  // the binding energy; an inflection can drive an l=1 dipole instability
  // (Dattathri et al. 2025; Weinberg 2023 for truncated halos)
  *e_lo = 0.;
  *e_hi = 0.;
  for (m = 0; m < nbin - 1 &&
              (m + 2) * gal->eddington_de < 0.99 * gal->eddington_psi[0];
       m++) {
    if (df[m + 1] < df[m]) {
      if (*e_lo == 0.)
        *e_lo = (m + 1) * gal->eddington_de;
      *e_hi = (m + 2) * gal->eddington_de;
    }
  }

  free(d);
  free(dd);
  return nneg;
}

// This function tries more tangential centres (beta0 < the requested one, down
// to -1) and returns in b_pos the first that gives a positive f1 and in b_mono
// the first that also grows monotonically with binding energy (1 if none):
// a core under a dominant baryonic centre has no isotropic equilibrium, but
// can have a tangential one (Ciotti 1996; An & Evans 2006: gamma >= 2 beta0)
static void eddington_suggest_beta(galaxy *gal, double *rad, double *nu,
                                   double beta0, double ra, double *b_pos,
                                   double *b_mono) {
  int i;
  const double trial[7] = {-0.1, -0.2, -0.3, -0.4, -0.5, -0.75, -1.0};
  double e_neg, e_lo, e_hi;
  double *df;

  df = calloc(EDDINGTON_NBIN, sizeof(double));
  if (!df) {
    fprintf(stderr, "[Error] Unable to allocate Eddington arrays\n");
    exit(0);
  }
  *b_pos = 1.;
  *b_mono = 1.;
  for (i = 0; i < 7; i++) {
    if (trial[i] >= beta0)
      continue;
    eddington_table(gal, rad, nu, trial[i], ra, df, &e_neg, &e_lo, &e_hi);
    if (e_neg == 0. && *b_pos == 1.)
      *b_pos = trial[i];
    if (e_neg == 0. && e_hi == 0.) {
      *b_mono = trial[i];
      break;
    }
  }
  free(df);
}

// This function tabulates the isotropic distribution function f(E) of a
// spherical component by Eddington inversion (Binney & Tremaine 2008, eq.
// 4.46b) in the spherical potential psi(r) of the whole galaxy, or f1(Q) of
// an anisotropic Cuddeford model if eddington_beta or eddington_ra are set.
// Ported from clumpIC (nbopy, Errani & Penarrubia 2020).
void fill_eddington_df(galaxy *gal, int component) {
  int k, m, n, c, nbin, nneg, others;
  unsigned long int i;
  double p, w, maxp, m_halo, m_other, outer;
  double e_neg, e_lo, e_hi, beta0, ra, psi0, b_pos, b_mono;
  double cos_t, phi_dir, rr;
  double *rad, *nu, *dm, *dmr;

  nbin = EDDINGTON_NBIN;
  rad = calloc(nbin, sizeof(double));
  nu = calloc(nbin, sizeof(double));
  dm = calloc(nbin, sizeof(double));
  dmr = calloc(nbin, sizeof(double));
  gal->eddington_psi = calloc(nbin, sizeof(double));
  gal->eddington_df = calloc(nbin, sizeof(double));
  gal->eddington_maxp = calloc(nbin, sizeof(double));
  if (!rad || !nu || !dm || !dmr || !gal->eddington_psi ||
      !gal->eddington_df || !gal->eddington_maxp) {
    fprintf(stderr, "[Error] Unable to allocate Eddington arrays\n");
    exit(0);
  }

  // Density of the component, with its cut, on log-spaced radii
  gal->eddington_lrmin = log(1e-3 * gal->comp_scale_length[component]);
  gal->eddington_dlr =
      (log(2.0 * gal->comp_cut[component]) - gal->eddington_lrmin) / (nbin - 1);
  for (k = 0; k < nbin; k++) {
    rad[k] = exp(gal->eddington_lrmin + k * gal->eddington_dlr);
    nu[k] = density_functions_pool(gal, rad[k], 0., 0., 1,
                                   gal->comp_model[component], component);
  }

  if (gal->comp_eddington_gauss[component] == 1) {
    // Shell theorem: psi(r) = G M(<r)/r + G int_r^inf dM/r', with the
    // analytic density of this component and the potential particles of the
    // other components (spherically averaged)
    outer = 0.;
    for (c = 0; c < AllVars.MaxCompNumber; c++) {
      if (c == component || gal->comp_npart_pot[c] == 0)
        continue;
      for (i = gal->comp_start_part[c];
           i < gal->comp_start_part[c] + gal->comp_npart_pot[c]; i++) {
        n = (int)ceil((log(gal->r_sph[i]) - gal->eddington_lrmin) /
                      gal->eddington_dlr);
        if (n < 0)
          n = 0;
        if (n >= nbin) {
          outer += gal->mass[i] / gal->r_sph[i];
          continue;
        }
        dm[n] += gal->mass[i];
        dmr[n] += gal->mass[i] / gal->r_sph[i];
      }
    }
    // Enclosed mass of the other components, exact at every
    // EDDINGTON_NSMOOTH-th radius and linear in between: removes the
    // particle shot noise in psi(r), which would otherwise wiggle f(E) at high
    // binding energies
    for (k = 1; k < nbin; k++)
      dm[k] += dm[k - 1];
    for (k = nbin - 1; k >= 0; k--) {
      m_other = dmr[k];
      dmr[k] = outer;
      outer += m_other;
    }
    for (k = 0; k < nbin - 1; k++) {
      n = (k / EDDINGTON_NSMOOTH) * EDDINGTON_NSMOOTH;
      c = n + EDDINGTON_NSMOOTH < nbin - 1 ? n + EDDINGTON_NSMOOTH : nbin - 1;
      if (k == n)
        continue;
      dm[k] = interpol(n, c, k, dm[n], dm[c]);
    }
    // Outer sum of m/r from the interpolated mass, so that psi(r) is the
    // potential of dm (separate interpolations give a spurious f(E) < 0)
    for (k = nbin - 2; k >= 0; k--)
      dmr[k] = dmr[k + 1] + 0.5 * (1.0 / rad[k] + 1.0 / rad[k + 1]) *
                                (dm[k + 1] - dm[k]);
    m_halo = 4.0 / 3.0 * pi * nu[0] * pow(rad[0], 3.0);
    for (k = 0; k < nbin; k++) {
      if (k > 0)
        m_halo += 2.0 * pi *
                  (nu[k - 1] * rad[k - 1] * rad[k - 1] + nu[k] * rad[k] * rad[k]) *
                  (rad[k] - rad[k - 1]);
      gal->eddington_psi[k] = G * (m_halo + dm[k]) / rad[k];
    }
    outer = 0.;
    for (k = nbin - 1; k >= 0; k--) {
      gal->eddington_psi[k] += outer + G * dmr[k];
      if (k > 0)
        outer += G * (2.0 * pi * (nu[k - 1] * rad[k - 1] + nu[k] * rad[k]) *
                      (rad[k] - rad[k - 1]));
    }
  } else {
    // Potential grids averaged over 16 x 32 directions
    for (k = 0; k < nbin; k++) {
      for (n = 0; n < 512; n++) {
        cos_t = -1.0 + (2.0 * (n / 32) + 1.0) / 16.0;
        phi_dir = 2.0 * pi * ((n % 32) + 0.5) / 32.0;
        rr = rad[k] * sqrt(1.0 - cos_t * cos_t);
        gal->eddington_psi[k] -=
            galaxy_total_potential(gal, rr * cos(phi_dir), rr * sin(phi_dir),
                                   rad[k] * cos_t, 0, 0) /
            512.;
      }
    }
  }

  beta0 = gal->comp_eddington_beta[component];
  ra = gal->comp_eddington_ra[component];
  if (beta0 >= 1.0) {
    fprintf(stderr,
            "\n[Error] Component %d: eddington_beta%d must be < 1 (now %.2lf).\n",
            component + 1, component + 1, beta0);
    exit(0);
  }
  if (beta0 != 0. || ra > 0.)
    printf("[ anisotropic: beta0=%.2lf ra=%.1lf ]", beta0, ra);
  others = 0;
  for (c = 0; c < AllVars.MaxCompNumber; c++)
    if (c != component && gal->comp_npart_pot[c] > 0)
      others = 1;

  psi0 = gal->eddington_psi[0];
  gal->eddington_de = psi0 / nbin;
  nneg = eddington_table(gal, rad, nu, beta0, ra, gal->eddington_df, &e_neg,
                         &e_lo, &e_hi);
  if (e_neg > 0.) {
    fprintf(stderr,
            "\n[Error] Component %d: the distribution function is negative "
            "(f < 0 at E/psi(0)=%.3lf): no equilibrium with these "
            "velocities.\n",
            component + 1, e_neg / psi0);
    if (e_neg > 0.5 * psi0) {
      if (others)
        fprintf(stderr,
                "[Error] It fails in the centre: the other components (disc, "
                "gas...) dominate the potential where this component is "
                "cored or shallow, and isotropic or radial orbits cannot hold "
                "it there (Ciotti 1996; An & Evans 2006).\n");
      else
        fprintf(stderr,
                "[Error] It fails in the centre: the inner density slope is "
                "too shallow for this anisotropy (An & Evans 2006: gamma >= 2 "
                "beta0).\n");
      eddington_suggest_beta(gal, rad, nu, beta0, ra, &b_pos, &b_mono);
      if (b_pos < 1.) {
        fprintf(stderr,
                "[Error] Tangential orbits in the centre allow it: "
                "eddington_beta%d %.2lf gives a positive f",
                component + 1, b_pos);
        if (b_mono == b_pos)
          fprintf(stderr,
                  " that also grows monotonically with binding energy.\n");
        else if (b_mono < 1.)
          fprintf(stderr, ", monotonic in binding energy from "
                          "eddington_beta%d %.2lf.\n",
                  component + 1, b_mono);
        else
          fprintf(stderr, ", but none down to -1 is monotonic in binding "
                          "energy (expect the beachball warning).\n");
        fprintf(stderr,
                "[Error] Set it (more circular orbits in the centre; beta = "
                "beta0 at all radii unless eddington_ra%d is set), or make "
                "the inner slope of component %d steeper.\n",
                component + 1, component + 1);
      } else {
        fprintf(stderr,
                "[Error] No eddington_beta%d down to -1 helps: make the inner "
                "slope of component %d steeper.\n",
                component + 1, component + 1);
      }
    } else {
      fprintf(stderr,
              "[Error] It fails at low binding energy, near the cut: the cut "
              "is too sharp for these velocities. Smooth it: raise "
              "sigma_cut%d (now %.2lf; e.g. 0.2).\n",
              component + 1, gal->comp_sigma_cut[component]);
      if (ra > 0.)
        fprintf(stderr,
                "[Error] Radial orbits at the cut need a smooth truncation: "
                "raise eddington_ra%d (now %.1lf) or set it to 0 (constant "
                "anisotropy).\n",
                component + 1, ra);
    }
    fprintf(stderr,
            "[Error] To come back to the old Gaussian draw instead, set "
            "eddington%d 0.\n",
            component + 1);
    exit(0);
  }
  if (nneg > 0)
    printf("[ f(E)<0 at %d most-bound E: set to 0 ]", nneg);

  if (e_hi > 0.) {
    printf("\n/////\t[Warning, beachball in the pool!] Component %d: there might be an inflection in "
           "your f(E) (it drops with binding energy for E/psi(0) in "
           "[%.3lf, %.3lf]).\n",
           component + 1, e_lo / psi0, e_hi / psi0);
    printf("/////\t[Warning, beachball in the pool!] It is physical, but not guaranteed stable: your "
           "cusp may start sloshing around like a beach ball in a pool (l=1 "
           "dipole mode, Dattathri et al. 2025).\n");
    printf("/////\t[Warning, beachball in the pool!] If your halo misbehaves, remember this warning. To "
           "solve it, smooth the cut (raise sigma_cut%d, now %.2lf) or make "
           "the profile's inner transition less abrupt (e.g. lower "
           "alpha_struct%d for model 21).\n/////\t\t",
           component + 1, gal->comp_sigma_cut[component], component + 1);
    if (others)
      printf("[Warning, beachball in the pool!] Part of your potential comes from other components "
             "(disc, gas...): a cusp under a baryon-dominated centre does "
             "this naturally, and Antonov's criterion only strictly covers a "
             "self-gravitating halo, so it may well be harmless. Still, keep "
             "an eye on the centre.\n/////\t\t");
    if (e_hi > 0.5 * psi0) {
      eddington_suggest_beta(gal, rad, nu, beta0, ra, &b_pos, &b_mono);
      if (b_mono < 1.)
        printf("[Warning, beachball in the pool!] Tangential orbits in the "
               "centre remove it: eddington_beta%d %.2lf gives a monotonic f "
               "(more circular orbits in the centre).\n/////\t\t",
               component + 1, b_mono);
      else
        printf("[Warning, beachball in the pool!] Tangential orbits do not "
               "remove it (none down to eddington_beta%d -1).\n/////\t\t",
               component + 1);
    }
  }

  // Maximum likelihood of E at each radius for the rejection sampling (10 per
  // cent tolerance): p(E) = f1(E) (2 (psi - E))^(1/2 - beta0)
  for (k = 0; k < nbin; k++) {
    maxp = 0.;
    for (m = 0;
         m < nbin && (m + 1) * gal->eddington_de <= gal->eddington_psi[k];
         m++) {
      w = 2.0 * (gal->eddington_psi[k] - (m + 1) * gal->eddington_de);
      p = gal->eddington_df[m] * (beta0 == 0. ? sqrt(w) : pow(w, 0.5 - beta0));
      if (p > maxp)
        maxp = p;
    }
    gal->eddington_maxp[k] = 1.1 * maxp;
  }

  free(rad);
  free(nu);
  free(dm);
  free(dmr);
}

// This function draws a speed at a given radius from the tabulated Eddington
// distribution function, by rejection sampling of the energy. For a Cuddeford
// model it is u = sqrt(v_r^2 + v_t^2 (1 + r^2 / ra^2)), with p(u) ~
// u^(2 - 2 beta0) f1(psi - u^2 / 2)
double eddington_speed_func(galaxy *gal, double radius, int component,
                            int tid) {
  int k, m;
  double x, y, psi_r, maxp_r, e, p;

  x = (log(radius) - gal->eddington_lrmin) / gal->eddington_dlr;
  if (x < 0.)
    x = 0.;
  if (x > EDDINGTON_NBIN - 1)
    x = EDDINGTON_NBIN - 1;
  k = (int)x;
  if (k > EDDINGTON_NBIN - 2)
    k = EDDINGTON_NBIN - 2;
  psi_r = interpol(k, k + 1, x, gal->eddington_psi[k], gal->eddington_psi[k + 1]);
  maxp_r =
      interpol(k, k + 1, x, gal->eddington_maxp[k], gal->eddington_maxp[k + 1]);
  do {
    e = gsl_rng_uniform(r[tid]) * psi_r;
    y = e / gal->eddington_de - 1.0;
    if (y < 0.) {
      p = gal->eddington_df[0];
    } else {
      m = (int)y;
      if (m > EDDINGTON_NBIN - 2)
        m = EDDINGTON_NBIN - 2;
      p = interpol(m, m + 1, y, gal->eddington_df[m], gal->eddington_df[m + 1]);
    }
    if (gal->comp_eddington_beta[component] == 0.)
      p *= sqrt(2.0 * (psi_r - e));
    else
      p *= pow(2.0 * (psi_r - e), 0.5 - gal->comp_eddington_beta[component]);
  } while (gsl_rng_uniform(r[tid]) * maxp_r > p);

  return sqrt(2.0 * (psi_r - e));
}

// This function checks that the azimuthal velocity dispersion verifies
// the lower limit of the Toomre stability cirterion imposed by the user
double v2a_r_toomre(galaxy *gal, double radius, double v2a_r, int component) {

  double gamma_sqrd, kappa_sqrd, h, force, dforcedr, Q, surface_density;
  double abserr, x, y, v2a_r_new;
  int tid;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  if (radius == 0.)
    return 0.;

  v2a_r_new = v2a_r;
  x = radius * cos(gal->theta_cyl[gal->index[tid]]);
  y = radius * sin(gal->theta_cyl[gal->index[tid]]);
  // Set the derivative step
  h = get_h_value(gal, x, y, gal->z[gal->index[tid]], 0, 0);
  // Calculate force and force derivative
  force = potential_deriv_wrapper_func(radius, gal);
  dforcedr = deriv_central2(gal, radius, h, potential_deriv_wrapper_func);

  kappa_sqrd = 3.0 * force / (radius) + dforcedr;
  gamma_sqrd = 4.0 * force / (kappa_sqrd * radius);
  // We take into account the contribution of the gas to the stability of the
  // system
  surface_density = surface_density_func(
      gal, radius, gal->theta_cyl[gal->index[tid]], 1, component);
  if (gal->comp_type[component] == 0) {
    Q = sqrt(gal->comp_cs_init[component] * fabs(kappa_sqrd)) /
        (pi * G * surface_density);
  } else {
    Q = sqrt(v2a_r * fabs(kappa_sqrd)) / (3.36 * G * surface_density);
  }
  // Check the value of the Toomre parameter
  if (gal->comp_Q_boost[component] > 0.) {
    Q = Q + gal->comp_Q_boost[component];
    v2a_r_new = pow(Q * 3.36 * G * surface_density, 2.0) / (fabs(kappa_sqrd));
  }
  if (Q < gal->comp_Q_lim[component] && gal->comp_Q_lim[component] > 0) {
    v2a_r_new =
        pow(gal->comp_Q_lim[component] * 3.36 * G * surface_density, 2.0) /
        (fabs(kappa_sqrd));
    Q = gal->comp_Q_lim[component];
  }
  if (gal->comp_Q_fixed[component] > 0) {
    v2a_r_new =
        pow(gal->comp_Q_fixed[component] * 3.36 * G * surface_density, 2.0) /
        (fabs(kappa_sqrd));
    Q = gal->comp_Q_fixed[component];
  }

  gal->comp_Q_min[component] = (Q < gal->comp_Q_min[component] && Q > 0.0)
                                   ? Q
                                   : gal->comp_Q_min[component];

  return v2a_r_new;
}

// This function computes the Toomre criterion
double toomre(galaxy *gal, double radius, double v2a_r, int component) {

  double kappa_sqrd, h, force, dforcedr, Q, surface_density;
  double x, y, save;
  int tid;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  if (radius == 0.)
    return 0.;

  x = radius * cos(gal->theta_cyl[gal->index[tid]]);
  y = radius * sin(gal->theta_cyl[gal->index[tid]]);
  save = gal->z[gal->index[tid]];
  gal->z[gal->index[tid]] = 0.;
  // Set the derivative step
  h = get_h_value(gal, x, y, gal->z[gal->index[tid]], 0, 0);
  // Calculate force and force derivative
  force = potential_deriv_wrapper_func(radius, gal);
  dforcedr = deriv_central2(gal, radius, h, potential_deriv_wrapper_func);

  kappa_sqrd = 3.0 * force / radius + dforcedr;
  // We take into account the contribution of the gas to the stability of the
  // system
  surface_density = surface_density_func(
      gal, radius, gal->theta_cyl[gal->index[tid]], 1, component);
  if (gal->comp_type[component] == 0) {
    Q = sqrt(gal->comp_cs_init[component] * fabs(kappa_sqrd)) /
        (pi * G * surface_density);
  } else {
    Q = sqrt(v2a_r * fabs(kappa_sqrd)) / (3.36 * G * surface_density);
  }
  gal->comp_Q_min[component] = (Q < gal->comp_Q_min[component] && Q > 0.0)
                                   ? Q
                                   : gal->comp_Q_min[component];
  gal->z[gal->index[tid]] = save;

  return Q;
}

// This function calculates the first velocity moment in the azimuthal
// direction for the a given flat component using the axisymmetric drift
// approximation
double sigma2_theta_epicycle_func(galaxy *gal, double radius, double v2a_r) {

  double gamma_sqrd, kappa_sqrd, h, force, dforcedr, surface_density;
  double sigma2_theta, x, y;
  int tid;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  x = radius * cos(gal->theta_cyl[gal->index[tid]]);
  y = radius * sin(gal->theta_cyl[gal->index[tid]]);
  // Set the derivative step
  h = get_h_value(gal, x, y, gal->z[gal->index[tid]], 0, 0);
  // Calculate force and force derivative
  force = potential_deriv_wrapper_func(radius, gal);
  dforcedr = deriv_central2(gal, radius, h, potential_deriv_wrapper_func);

  if (force == 0.)
    return 0.0;

  kappa_sqrd = 3.0 * force / (radius) + dforcedr;
  gamma_sqrd = 4.0 * force / (kappa_sqrd * radius);

  sigma2_theta = (v2a_r / gamma_sqrd);
  sigma2_theta = (sigma2_theta > 0. ? sigma2_theta : 0.);

  return sigma2_theta;
}

// Gas theta squared velocity component
// This formulation is the same as the one used by Springel et al. 2005
double v2_theta_gas_func(galaxy *gal, double radius, double z, int component) {

  double v2_theta_gas, v_c2, pressure_force, save;
  double h, abserr, density_derivative, x, y;
  int tid;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  radius = fabs(radius);
  x = radius * cos(gal->theta_cyl[gal->index[tid]]);
  y = radius * sin(gal->theta_cyl[gal->index[tid]]);
  gal->selected_comp[tid] = component;
  // Set the derivative step
  h = get_h_value(gal, x, y, gal->z[gal->index[tid]], 0, 0);
  // Save z coordinate
  save = gal->z[gal->index[tid]];
  // Integrations done in the z=0 plane
  gal->z[gal->index[tid]] = 0.;
  density_derivative = deriv_forward(gal, radius, h, density_wrapper_func);
  v_c2 = pow(v_c_func(gal, radius), 2.0);
  pressure_force =
      radius * (pow(gal->comp_cs_init[component], 2.0) * density_derivative) /
      density_wrapper_func(radius, gal);
  v2_theta_gas = v_c2 + pressure_force;
  if (v2_theta_gas < 0)
    v2_theta_gas = 0.;
  if (radius > gal->comp_cut[component] + 3 * gal->comp_sigma_cut[component])
    v2_theta_gas = 0.;
  // Restore z coordinate
  gal->z[gal->index[tid]] = save;

  return v2_theta_gas;
}

// A wrapper for the gas density function.
double density_wrapper_func(double radius, void *params) {

  int i, tid, component;
  double theta, rho, x, y, sigma;
  galaxy *gal = (galaxy *)params;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  component = gal->selected_comp[tid];
  x = radius * cos(gal->theta_cyl[gal->index[tid]]);
  y = radius * sin(gal->theta_cyl[gal->index[tid]]);

  rho = 0.0;
  for (i = 0; i < AllVars.MaxCompNumber; i++) {
    if (gal->comp_type[i] == 0) {
      if (gal->pseudo[tid]) {
        rho += pseudo_density_gas_func(
            gal, fabs(radius), gal->theta_cyl[gal->index[tid]],
            gal->z[gal->index[tid]], 0,
            gal->comp_model[gal->selected_comp[tid]], gal->selected_comp[tid],
            gal->comp_spherical_hydro_eq[component]);
      } else {
        rho += density_functions_pool(
            gal, fabs(radius), gal->theta_cyl[gal->index[tid]],
            gal->z[gal->index[tid]], 0,
            gal->comp_model[gal->selected_comp[tid]], gal->selected_comp[tid]);
      }
    }
  }

  return rho;
}

// The circular velocity function. This function returns the velocity
double v_c_func(galaxy *gal, double radius) {

  double v_c, rforce, save;
  int tid;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  if (radius <= 0.0)
    return 0.;
  rforce = galaxy_rforce_func(gal, radius);
  v_c = sqrt(radius * rforce);

  if (rforce < 0)
    return 0.;
  else
    return v_c;
}

// This function calculates the force on a test particle due to the disk
// at a point with a cylindrical radius r. This is used to calculate the
// velocity dispersion.
//
// This function simply performs a five point differentiation around
// x,y,z in the cylindrical radius direction with a small stepsize.
//
// This function is specially formatted for the velocity dispersion
// routines.
double galaxy_rforce_func(galaxy *gal, double radius) {

  int tid;
  double force, h, abserr;
  double x, y, r_sph;
  double sigma, transition_factor1, transition_factor2;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  x = radius * cos(gal->theta_cyl[gal->index[tid]]);
  y = radius * sin(gal->theta_cyl[gal->index[tid]]);

  h = get_h_value(gal, x, y, gal->z[gal->index[tid]], 0, 0);

  force = deriv_central2(gal, radius, h, galaxyr_potential_wrapper_func);

  return force;
}

// This function calculates the force on a test particle due to the disk
// at a point with an height z. This is used to calculate the velocity
// dispersion.
//
// This function simply performs a five point differentiation around
// x,y,z in the z direction with a small stepsize.
//
// This function is specially formatted for the velocity dispersion
// routines.
double galaxy_zforce_func(galaxy *gal, double z) {

  int tid;
  double force, h, abserr;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  h = get_h_value(gal, gal->x[gal->index[tid]], gal->y[gal->index[tid]], z, 0,
                  0);

  force = deriv_central2(gal, z, h, galaxyz_potential_wrapper_func);

  return force;
}

// This function calculates the force on a test particle due to the global
// potential at a spherical radius r_psh. This is used to calculate the velocity
// dispersion.
//
// This function simply performs a five point differentiation around
// x,y,z in the spherical radius direction with a small stepsize.
//
// This function is specially formatted for the velocity dispersion
// routines.
double galaxy_rsphforce_func(galaxy *gal, double r_sph) {

  int tid;
  double force, h, abserr;

#if USE_THREADS == 1
  tid = omp_get_thread_num();
#else
  tid = 0;
#endif

  h = get_h_value(gal, gal->x[gal->index[tid]], gal->y[gal->index[tid]],
                  gal->z[gal->index[tid]], 0, 0);

  force = deriv_central2(gal, r_sph, h, galaxyrsph_potential_wrapper_func);

  return force;
}

// This function computes the total angular momentum of a given component using
// the particles
double Jtot_func(galaxy *gal, int component) {
  unsigned long int i;
  double Jx, Jy, Jz, J;

  Jx = 0.;
  Jy = 0.;
  Jz = 0.;
  for (i = gal->comp_start_part[component];
       i < gal->comp_start_part[component] + gal->comp_npart_pot[component];
       i++) {
    if (gal->r_sph[i] <= gal->r200) {
      Jx += gal->mass[i] *
            (gal->y[i] * gal->vel_z[i] - gal->z[i] * gal->vel_y[i]);
      Jy += gal->mass[i] *
            (gal->z[i] * gal->vel_x[i] - gal->x[i] * gal->vel_z[i]);
      Jz += gal->mass[i] *
            (gal->x[i] * gal->vel_y[i] - gal->y[i] * gal->vel_x[i]);
    }
  }
  J = sqrt(Jx * Jx + Jy * Jy + Jz * Jz);

  return J;
}
