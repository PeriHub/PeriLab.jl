/* SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
 *
 * SPDX-License-Identifier: BSD-3-Clause
 *
 * UMAT without stress for test_UMAT_damage.jl. State variables: number of evaluations, sum of
 * DSTRAN(1), sum of DFGRD1(1,1) - DFGRD0(1,1).
 * gcc -shared -fPIC -O1 -o libumat_count.so umat_count.c
 */
void umat_(double *stress, double *statev, double *ddsdde, double *sse, double *spd,
           double *scd, double *rpl, double *ddsddt, double *drplde, double *drpldt,
           double *stran, double *dstran, double *time, double *dtime, double *temp,
           double *dtemp, double *predef, double *dpred, char *cmname, long *ndi,
           long *nshr, long *ntens, long *nstatv, double *props, long *nprops,
           double *coords, double *drot, double *pnewdt, double *celent, double *dfgrd0,
           double *dfgrd1)
{
    statev[0] += 1.0;
    statev[1] += dstran[0];
    statev[2] += dfgrd1[0] - dfgrd0[0];
}
