// kernel.h must come first: biotsavart.h and pregpu.h rely on it.
#include "kernel.h"

#include "biotsavart.h"
#include "pregpu.h"

// --- added from here
// ★ ExaFMMのシステムとは完全に独立した、専用の定数メモリを作ります
__constant__ gpureal fmm_walls[4];
// --- added to here

void Kernel::BiotSavartInit() {
  startTimer("Init GPU     ");              // Start timer
  cudaDeviceReset();                        // Exit GPU thread
  cudaSetDevice(MPIRANK % GPUS);            // Set GPU device
  cudaDeviceSynchronize();                  // Sync GPU threads
  stopTimer("Init GPU     ", MPIRANK == 0); // Stop timer & print
  eraseTimer("Init GPU     ");              // Erase timer
}

__device__ void BiotSavartP2M_core(gpureal *target, gpureal rho, gpureal alpha,
                                   gpureal beta, gpureal *sourceShrd,
                                   int ithread) {
  __shared__ gpureal factShrd[2 * P];
  gpureal Ynm;
  gpureal fact = 1;
  for (int i = 0; i < 2 * P; ++i) {
    factShrd[i] = fact;
    fact *= i + 1;
  }
  __syncthreads();
  int nn = floorf(sqrtf(2 * threadIdx.x + 0.25) - 0.5);
  int mm = 0;
  for (int i = 0; i <= nn; ++i)
    mm += i;
  mm = threadIdx.x - mm;
  if (threadIdx.x >= NTERM)
    nn = mm = 0;
  gpureal x = cosf(alpha);
  gpureal s = sqrtf(1 - x * x);
  fact = 1;
  gpureal pn = 1;
  gpureal rhom = 1;
  for (int m = 0; m < mm; ++m) {
    rhom *= rho;
    pn = -pn * fact * s;
    fact += 2;
  }
  int m = mm;
  gpureal p = pn;
  if (mm == nn)
    Ynm = rhom * p * rsqrtf(factShrd[2 * m]);
  gpureal p1 = p;
  p = x * (2 * m + 1) * p;
  rhom *= rho;
  gpureal rhon = rhom;
  for (int n = m + 1; n <= nn; ++n) {
    if (n == nn) {
      Ynm = rhon * p * rsqrtf(factShrd[n + m] / factShrd[n - m]);
    }
    gpureal p2 = p1;
    p1 = p;
    p = (x * (2 * n + 1) * p1 - (n + m) * p2) / (n - m + 1);
    rhon *= rho;
  }
  gpureal ere = cosf(-mm * beta);
  gpureal eim = sinf(-mm * beta);
  target[0] += sourceShrd[6 * ithread + 3] * Ynm * ere;
  target[1] += sourceShrd[6 * ithread + 3] * Ynm * eim;
  target[2] += sourceShrd[6 * ithread + 4] * Ynm * ere;
  target[3] += sourceShrd[6 * ithread + 4] * Ynm * eim;
  target[4] += sourceShrd[6 * ithread + 5] * Ynm * ere;
  target[5] += sourceShrd[6 * ithread + 5] * Ynm * eim;
}

__global__ void BiotSavartP2M_GPU(int *keysGlob, int *rangeGlob,
                                  gpureal *targetGlob, gpureal *sourceGlob) {
  int keys = keysGlob[blockIdx.x];
  int numList = rangeGlob[keys];
  gpureal target[6] = {0, 0, 0, 0, 0, 0};
  __shared__ gpureal targetShrd[3];
  __shared__ gpureal sourceShrd[6 * THREADS];
  int itarget = blockIdx.x * THREADS;
  targetShrd[0] = targetGlob[6 * itarget + 0];
  targetShrd[1] = targetGlob[6 * itarget + 1];
  targetShrd[2] = targetGlob[6 * itarget + 2];
  for (int ilist = 0; ilist < numList; ++ilist) {
    int begin = rangeGlob[keys + 3 * ilist + 1];
    int size = rangeGlob[keys + 3 * ilist + 2];
    for (int iblok = 0; iblok < (size - 1) / THREADS; ++iblok) {
      int isource = begin + iblok * THREADS + threadIdx.x;
      __syncthreads();
      sourceShrd[6 * threadIdx.x + 0] = sourceGlob[7 * isource + 0];
      sourceShrd[6 * threadIdx.x + 1] = sourceGlob[7 * isource + 1];
      sourceShrd[6 * threadIdx.x + 2] = sourceGlob[7 * isource + 2];
      sourceShrd[6 * threadIdx.x + 3] = sourceGlob[7 * isource + 3];
      sourceShrd[6 * threadIdx.x + 4] = sourceGlob[7 * isource + 4];
      sourceShrd[6 * threadIdx.x + 5] = sourceGlob[7 * isource + 5];
      __syncthreads();
      for (int i = 0; i < THREADS; ++i) {
        float3 d;
        d.x = sourceShrd[6 * i + 0] - targetShrd[0];
        d.y = sourceShrd[6 * i + 1] - targetShrd[1];
        d.z = sourceShrd[6 * i + 2] - targetShrd[2];
        gpureal rho, alpha, beta;
        cart2sph(rho, alpha, beta, d.x, d.y, d.z);
        BiotSavartP2M_core(target, rho, alpha, beta, sourceShrd, i);
      }
    }
    int iblok = (size - 1) / THREADS;
    int isource = begin + iblok * THREADS + threadIdx.x;
    __syncthreads();
    if (threadIdx.x < size - iblok * THREADS) {
      sourceShrd[6 * threadIdx.x + 0] = sourceGlob[7 * isource + 0];
      sourceShrd[6 * threadIdx.x + 1] = sourceGlob[7 * isource + 1];
      sourceShrd[6 * threadIdx.x + 2] = sourceGlob[7 * isource + 2];
      sourceShrd[6 * threadIdx.x + 3] = sourceGlob[7 * isource + 3];
      sourceShrd[6 * threadIdx.x + 4] = sourceGlob[7 * isource + 4];
      sourceShrd[6 * threadIdx.x + 5] = sourceGlob[7 * isource + 5];
    }
    __syncthreads();
    for (int i = 0; i < size - iblok * THREADS; ++i) {
      float3 d;
      d.x = sourceShrd[6 * i + 0] - targetShrd[0];
      d.y = sourceShrd[6 * i + 1] - targetShrd[1];
      d.z = sourceShrd[6 * i + 2] - targetShrd[2];
      gpureal rho, alpha, beta;
      cart2sph(rho, alpha, beta, d.x, d.y, d.z);
      BiotSavartP2M_core(target, rho, alpha, beta, sourceShrd, i);
    }
  }
  itarget = blockIdx.x * THREADS + threadIdx.x;
  targetGlob[6 * itarget + 0] = target[0];
  targetGlob[6 * itarget + 1] = target[1];
  targetGlob[6 * itarget + 2] = target[2];
  targetGlob[6 * itarget + 3] = target[3];
  targetGlob[6 * itarget + 4] = target[4];
  targetGlob[6 * itarget + 5] = target[5];
}

__device__ void BiotSavartM2M_core(gpureal *target, gpureal beta,
                                   gpureal *factShrd, gpureal *YnmShrd,
                                   gpureal *sourceShrd) {
  int j = floorf(sqrtf(2 * threadIdx.x + 0.25) - 0.5);
  int k = 0;
  for (int i = 0; i <= j; ++i)
    k += i;
  k = threadIdx.x - k;
  if (threadIdx.x >= NTERM)
    j = k = 0;
  gpureal ajk = ODDEVEN(j) * rsqrtf(factShrd[j - k] * factShrd[j + k]);
  for (int n = 0; n <= j; ++n) {
    for (int m = -n; m <= min(k - 1, n); ++m) {
      if (j - n >= k - m) {
        int nm = n * n + n + m;
        int jnkms = (j - n) * (j - n + 1) / 2 + k - m;
        gpureal ere = cosf(-m * beta);
        gpureal eim = sinf(-m * beta);
        gpureal ajnkm =
            rsqrtf(factShrd[j - n - k + m] * factShrd[j - n + k - m]);
        gpureal cnm = ODDEVEN((m - abs(m)) / 2 + j);
        cnm *= ajnkm / ajk * YnmShrd[nm];
        gpureal CnmReal = cnm * ere;
        gpureal CnmImag = cnm * eim;
        target[0] += sourceShrd[6 * jnkms + 0] * CnmReal;
        target[0] -= sourceShrd[6 * jnkms + 1] * CnmImag;
        target[1] += sourceShrd[6 * jnkms + 0] * CnmImag;
        target[1] += sourceShrd[6 * jnkms + 1] * CnmReal;
        target[2] += sourceShrd[6 * jnkms + 2] * CnmReal;
        target[2] -= sourceShrd[6 * jnkms + 3] * CnmImag;
        target[3] += sourceShrd[6 * jnkms + 2] * CnmImag;
        target[3] += sourceShrd[6 * jnkms + 3] * CnmReal;
        target[4] += sourceShrd[6 * jnkms + 4] * CnmReal;
        target[4] -= sourceShrd[6 * jnkms + 5] * CnmImag;
        target[5] += sourceShrd[6 * jnkms + 4] * CnmImag;
        target[5] += sourceShrd[6 * jnkms + 5] * CnmReal;
      }
    }
    for (int m = k; m <= n; ++m) {
      if (j - n >= m - k) {
        int nm = n * n + n + m;
        int jnkms = (j - n) * (j - n + 1) / 2 - k + m;
        gpureal ere = cosf(-m * beta);
        gpureal eim = sinf(-m * beta);
        gpureal ajnkm =
            rsqrtf(factShrd[j - n - k + m] * factShrd[j - n + k - m]);
        gpureal cnm = ODDEVEN(k + j + m);
        cnm *= ajnkm / ajk * YnmShrd[nm];
        gpureal CnmReal = cnm * ere;
        gpureal CnmImag = cnm * eim;
        target[0] += sourceShrd[6 * jnkms + 0] * CnmReal;
        target[0] += sourceShrd[6 * jnkms + 1] * CnmImag;
        target[1] += sourceShrd[6 * jnkms + 0] * CnmImag;
        target[1] -= sourceShrd[6 * jnkms + 1] * CnmReal;
        target[2] += sourceShrd[6 * jnkms + 2] * CnmReal;
        target[2] += sourceShrd[6 * jnkms + 3] * CnmImag;
        target[3] += sourceShrd[6 * jnkms + 2] * CnmImag;
        target[3] -= sourceShrd[6 * jnkms + 3] * CnmReal;
        target[4] += sourceShrd[6 * jnkms + 4] * CnmReal;
        target[4] += sourceShrd[6 * jnkms + 5] * CnmImag;
        target[5] += sourceShrd[6 * jnkms + 4] * CnmImag;
        target[5] -= sourceShrd[6 * jnkms + 5] * CnmReal;
      }
    }
  }
}

__global__ void BiotSavartM2M_GPU(int *keysGlob, int *rangeGlob,
                                  gpureal *targetGlob, gpureal *sourceGlob) {
  int keys = keysGlob[blockIdx.x];
  int numList = rangeGlob[keys];
  gpureal target[6] = {0, 0, 0, 0, 0, 0};
  __shared__ gpureal sourceShrd[6 * THREADS];
  __shared__ gpureal factShrd[2 * P];
  __shared__ gpureal YnmShrd[P * P];
  gpureal fact = 1;
  for (int i = 0; i < 2 * P; ++i) {
    factShrd[i] = fact;
    fact *= i + 1;
  }
  __syncthreads();
  int itarget = blockIdx.x * THREADS;
  for (int ilist = 0; ilist < numList; ++ilist) {
    int begin = rangeGlob[keys + 3 * ilist + 1];
    float3 d;
    d.x = targetGlob[6 * itarget + 0] - sourceGlob[begin + 0];
    d.y = targetGlob[6 * itarget + 1] - sourceGlob[begin + 1];
    d.z = targetGlob[6 * itarget + 2] - sourceGlob[begin + 2];
    __syncthreads();
    if (threadIdx.x < NTERM) {
      sourceShrd[6 * threadIdx.x + 0] = sourceGlob[begin + 6 * threadIdx.x + 3];
      sourceShrd[6 * threadIdx.x + 1] = sourceGlob[begin + 6 * threadIdx.x + 4];
      sourceShrd[6 * threadIdx.x + 2] = sourceGlob[begin + 6 * threadIdx.x + 5];
      sourceShrd[6 * threadIdx.x + 3] = sourceGlob[begin + 6 * threadIdx.x + 6];
      sourceShrd[6 * threadIdx.x + 4] = sourceGlob[begin + 6 * threadIdx.x + 7];
      sourceShrd[6 * threadIdx.x + 5] = sourceGlob[begin + 6 * threadIdx.x + 8];
    }
    __syncthreads();
    gpureal rho, alpha, beta;
    cart2sph(rho, alpha, beta, d.x, d.y, d.z);
    evalMultipole(YnmShrd, rho, alpha, factShrd);
    BiotSavartM2M_core(target, beta, factShrd, YnmShrd, sourceShrd);
  }
  itarget = blockIdx.x * THREADS + threadIdx.x;
  targetGlob[6 * itarget + 0] = target[0];
  targetGlob[6 * itarget + 1] = target[1];
  targetGlob[6 * itarget + 2] = target[2];
  targetGlob[6 * itarget + 3] = target[3];
  targetGlob[6 * itarget + 4] = target[4];
  targetGlob[6 * itarget + 5] = target[5];
}

void Kernel::BiotSavartM2M_CPU() {
  const complex I(0., 1.); // Imaginary unit
  vect dist = CI->X - CJ->X;
  real rho, alpha, beta;
  cart2sph(rho, alpha, beta, dist);
  evalMultipole(rho, alpha, -beta);
  for (int j = 0; j != P; ++j) {
    for (int k = 0; k <= j; ++k) {
      const int jk = j * j + j + k;
      const int jks = j * (j + 1) / 2 + k;
      complex M[3] = {0., 0., 0.};
      for (int n = 0; n <= j; ++n) {
        for (int m = -n; m <= std::min(k - 1, n); ++m) {
          if (j - n >= k - m) {
            const int jnkm = (j - n) * (j - n) + j - n + k - m;
            const int jnkms = (j - n) * (j - n + 1) / 2 + k - m;
            const int nm = n * n + n + m;
            for (int d = 0; d != 3; ++d) {
              M[d] += CJ->M[3 * jnkms + d] * std::pow(I, double(m - abs(m))) *
                      Ynm[nm] *
                      double(ODDEVEN(n) * Anm[nm] * Anm[jnkm] / Anm[jk]);
            }
          }
        }
        for (int m = k; m <= n; ++m) {
          if (j - n >= m - k) {
            const int jnkm = (j - n) * (j - n) + j - n + k - m;
            const int jnkms = (j - n) * (j - n + 1) / 2 - k + m;
            const int nm = n * n + n + m;
            for (int d = 0; d != 3; ++d) {
              M[d] +=
                  std::conj(CJ->M[3 * jnkms + d]) * Ynm[nm] *
                  double(ODDEVEN(k + n + m) * Anm[nm] * Anm[jnkm] / Anm[jk]);
            }
          }
        }
      }
      for (int d = 0; d != 3; ++d) {
        CI->M[3 * jks + d] += M[d];
      }
    }
  }
}

__device__ void BiotSavartM2L_core(gpureal *target, gpureal beta,
                                   gpureal *factShrd, gpureal *YnmShrd,
                                   gpureal *sourceShrd) {
  int j = floorf(sqrtf(2 * threadIdx.x + 0.25) - 0.5);
  int k = 0;
  for (int i = 0; i <= j; ++i)
    k += i;
  k = threadIdx.x - k;
  if (threadIdx.x >= NTERM)
    j = k = 0;
  gpureal ajk = ODDEVEN(j) * rsqrtf(factShrd[j - k] * factShrd[j + k]);
  for (int n = 0; n < P; ++n) {
    for (int m = -n; m < 0; ++m) {
      int jnkm = (j + n) * (j + n + 1) / 2 - m + k;
      gpureal ere = cosf((m - k) * beta);
      gpureal eim = sinf((m - k) * beta);
      gpureal anm = rsqrtf(factShrd[n - m] * factShrd[n + m]);
      gpureal cnm = anm * ajk * YnmShrd[jnkm];
      gpureal CnmReal = cnm * ere;
      gpureal CnmImag = cnm * eim;
      int i = n * (n + 1) / 2 - m;
      target[0] += sourceShrd[6 * i + 0] * CnmReal;
      target[0] += sourceShrd[6 * i + 1] * CnmImag;
      target[1] += sourceShrd[6 * i + 0] * CnmImag;
      target[1] -= sourceShrd[6 * i + 1] * CnmReal;
      target[2] += sourceShrd[6 * i + 2] * CnmReal;
      target[2] += sourceShrd[6 * i + 3] * CnmImag;
      target[3] += sourceShrd[6 * i + 2] * CnmImag;
      target[3] -= sourceShrd[6 * i + 3] * CnmReal;
      target[4] += sourceShrd[6 * i + 4] * CnmReal;
      target[4] += sourceShrd[6 * i + 5] * CnmImag;
      target[5] += sourceShrd[6 * i + 4] * CnmImag;
      target[5] -= sourceShrd[6 * i + 5] * CnmReal;
    }
    for (int m = 0; m <= n; ++m) {
      int jnkm = (j + n) * (j + n + 1) / 2 + abs(m - k);
      gpureal ere = cosf((m - k) * beta);
      gpureal eim = sinf((m - k) * beta);
      gpureal anm = rsqrtf(factShrd[n - m] * factShrd[n + m]);
      gpureal cnm = ODDEVEN((abs(k - m) - k - m) / 2);
      cnm *= anm * ajk * YnmShrd[jnkm];
      gpureal CnmReal = cnm * ere;
      gpureal CnmImag = cnm * eim;
      int i = n * (n + 1) / 2 + m;
      target[0] += sourceShrd[6 * i + 0] * CnmReal;
      target[0] -= sourceShrd[6 * i + 1] * CnmImag;
      target[1] += sourceShrd[6 * i + 0] * CnmImag;
      target[1] += sourceShrd[6 * i + 1] * CnmReal;
      target[2] += sourceShrd[6 * i + 2] * CnmReal;
      target[2] -= sourceShrd[6 * i + 3] * CnmImag;
      target[3] += sourceShrd[6 * i + 2] * CnmImag;
      target[3] += sourceShrd[6 * i + 3] * CnmReal;
      target[4] += sourceShrd[6 * i + 4] * CnmReal;
      target[4] -= sourceShrd[6 * i + 5] * CnmImag;
      target[5] += sourceShrd[6 * i + 4] * CnmImag;
      target[5] += sourceShrd[6 * i + 5] * CnmReal;
    }
  }
}

// Multipole coefficients of the sources mirrored by a wall, computed from those
// of the original sources (term t = n(n+1)/2 + m, m >= 0; 6 values per term:
// Re/Im of M_x, M_y, M_z). With alpha = polar angle from z, beta = azimuth:
//  - y wall (y -> -y): beta -> -beta,       hence M_n^m -> conj(M_n^m)
//  - z wall (z -> -z): alpha -> pi - alpha, hence M_n^m -> (-1)^(n+m) M_n^m
//  - the strength g is a pseudo-vector: its component normal to the wall is
//    kept, its tangential components flip sign (same rule as
//    addMirroredPoints and BiotSavartP2P_core_mirror).
// The mirrored cell centers are handled in BiotSavartM2L_GPU.
__device__ inline void BiotSavartReflectMultipole(gpureal *dst,
                                                  const gpureal *src, int t,
                                                  bool reflY, bool reflZ) {
  int n = floorf(sqrtf(2 * t + 0.25) - 0.5);
  int m = t - n * (n + 1) / 2;
  gpureal par = (reflZ && ((n + m) & 1)) ? -1 : 1; // (-1)^(n+m) for a z wall
  gpureal cj = reflY ? -1 : 1;                     // conjugation for a y wall
  gpureal sY = reflY ? -1 : 1;
  gpureal sZ = reflZ ? -1 : 1;
  gpureal s[3] = {sY * sZ, sZ, sY}; // pseudo-vector signs (g_x, g_y, g_z)
  for (int d = 0; d < 3; ++d) {
    dst[6 * t + 2 * d + 0] = s[d] * par * src[6 * t + 2 * d + 0];
    dst[6 * t + 2 * d + 1] = s[d] * par * cj * src[6 * t + 2 * d + 1];
  }
}

// ---- 鏡像をオリジナルで利用版 ---
__global__ void BiotSavartM2L_GPU(int *keysGlob, int *rangeGlob,
                                  gpureal *targetGlob, gpureal *sourceGlob) {
  int keys = keysGlob[blockIdx.x];
  int numList = rangeGlob[keys];
  gpureal D0 = -constDevc[0];
  gpureal target[6] = {0, 0, 0, 0, 0, 0};
  __shared__ gpureal sourceShrd[6 * THREADS];
  __shared__ gpureal
      sourceMirShrd[6 * NTERM]; // coefficients of the mirrored sources
  __shared__ gpureal factShrd[2 * P];
  __shared__ gpureal YnmShrd[4 * NTERM];

  // 壁座標
  gpureal Ymin = fmm_walls[0];
  gpureal Ymax = fmm_walls[1];
  gpureal Zmin = fmm_walls[2];
  gpureal Zmax = fmm_walls[3];

  gpureal sgnY_arr[3] = {1.0, -1.0, -1.0};
  gpureal shiftY_arr[3] = {0.0, 2.0 * Ymin, 2.0 * Ymax};
  gpureal sgnZ_arr[3] = {1.0, -1.0, -1.0};
  gpureal shiftZ_arr[3] = {0.0, 2.0 * Zmin, 2.0 * Zmax};

  gpureal fact = 1;
  for (int i = 0; i < 2 * P; ++i) {
    factShrd[i] = fact;
    fact *= i + 1;
  }
  __syncthreads();

  int itarget0 = blockIdx.x * THREADS; // セル中心座標取得用
  for (int ilist = 0; ilist < numList; ++ilist) {
    int begin = rangeGlob[keys + 3 * ilist + 1];
    int Iperiodic = rangeGlob[keys + 3 * ilist + 3];
    __syncthreads();
    if (threadIdx.x < NTERM) {
      sourceShrd[6 * threadIdx.x + 0] = sourceGlob[begin + 6 * threadIdx.x + 3];
      sourceShrd[6 * threadIdx.x + 1] = sourceGlob[begin + 6 * threadIdx.x + 4];
      sourceShrd[6 * threadIdx.x + 2] = sourceGlob[begin + 6 * threadIdx.x + 5];
      sourceShrd[6 * threadIdx.x + 3] = sourceGlob[begin + 6 * threadIdx.x + 6];
      sourceShrd[6 * threadIdx.x + 4] = sourceGlob[begin + 6 * threadIdx.x + 7];
      sourceShrd[6 * threadIdx.x + 5] = sourceGlob[begin + 6 * threadIdx.x + 8];
    }
    __syncthreads();

    int I = 0;
    for (int ix = -1; ix <= 1; ++ix) {
      for (int iy = -1; iy <= 1; ++iy) {
        for (int iz = -1; iz <= 1; ++iz, ++I) {
          if (Iperiodic & (1 << I)) {
            // 鏡像ループ
            for (int my = 0; my < 3; ++my) {
              for (int mz = 0; mz < 3; ++mz) {
                float3 d; // ここで宣言して毎回リセット
                // d.x = ix * D0;
                // d.y = iy * D0;
                // d.z = iz * D0;
                //// ターゲットセルの座標 - 鏡像ソースセルの座標
                // d.x += targetGlob[6*itarget0+0] - sourceGlob[begin+0];
                // d.y += targetGlob[6*itarget0+1] - (sgnY_arr[my] *
                // sourceGlob[begin+1] + shiftY_arr[my]); d.z +=
                // targetGlob[6*itarget0+2] - (sgnZ_arr[mz] *
                // sourceGlob[begin+2] + shiftZ_arr[mz]);
                //  周期境界のシフトを一旦計算
                gpureal shiftX = ix * D0;
                gpureal shiftY = iy * D0;
                gpureal shiftZ = iz * D0;

                // ターゲットとソースの距離計算を、蓄積させずに毎回計算する
                // D0 は周期境界によるシフト
                // sgnY_arr, shiftY_arr による壁反射処理と周期シフトの組み合わせ
                // ターゲット座標 - (鏡像処理されたソース座標 + 周期シフト)
                d.x = (targetGlob[6 * itarget0 + 0] - sourceGlob[begin + 0]) +
                      shiftX;
                d.y = (targetGlob[6 * itarget0 + 1] -
                       sourceGlob[begin + 1] * sgnY_arr[my]) -
                      shiftY_arr[my] + shiftY;
                d.z = (targetGlob[6 * itarget0 + 2] -
                       sourceGlob[begin + 2] * sgnZ_arr[mz]) -
                      shiftZ_arr[mz] + shiftZ;

                // All threads must be done with the previous M2L before
                // YnmShrd (evalLocal) and sourceMirShrd are overwritten.
                __syncthreads();

                // Mirror cell: use the coefficients of the mirrored sources,
                // not those of the original sources.
                const bool reflY = (my != 0);
                const bool reflZ = (mz != 0);
                gpureal *src = sourceShrd;
                if (reflY || reflZ) {
                  if (threadIdx.x < NTERM)
                    BiotSavartReflectMultipole(sourceMirShrd, sourceShrd,
                                               threadIdx.x, reflY, reflZ);
                  src = sourceMirShrd;
                }

                gpureal rho, alpha, beta;
                cart2sph(rho, alpha, beta, d.x, d.y, d.z);
                evalLocal(YnmShrd, rho, alpha,
                          factShrd); // ends with __syncthreads
                BiotSavartM2L_core(target, beta, factShrd, YnmShrd, src);
              }
            }
          }
        }
      }
    }
  }
  int itarget = blockIdx.x * THREADS + threadIdx.x;
  targetGlob[6 * itarget + 0] = target[0];
  targetGlob[6 * itarget + 1] = target[1];
  targetGlob[6 * itarget + 2] = target[2];
  targetGlob[6 * itarget + 3] = target[3];
  targetGlob[6 * itarget + 4] = target[4];
  targetGlob[6 * itarget + 5] = target[5];
}

/*
// --- オリジナルの BiotSavartM2L_GPU ---
__global__ void BiotSavartM2L_GPU(int *keysGlob, int *rangeGlob, gpureal
*targetGlob, gpureal *sourceGlob) { int keys = keysGlob[blockIdx.x]; int numList
= rangeGlob[keys]; gpureal D0 = -constDevc[0]; gpureal target[6] = {0, 0, 0, 0,
0, 0};
  __shared__ gpureal sourceShrd[6*THREADS];
  __shared__ gpureal factShrd[2*P];
  __shared__ gpureal YnmShrd[4*NTERM];
  gpureal fact = 1;
  for( int i=0; i<2*P; ++i ) {
    factShrd[i] = fact;
    fact *= i + 1;
  }
  __syncthreads();
  int itarget = blockIdx.x * THREADS;
  for( int ilist=0; ilist<numList; ++ilist ) {
    int begin     = rangeGlob[keys+3*ilist+1];
    int Iperiodic = rangeGlob[keys+3*ilist+3];
    __syncthreads();
    if( threadIdx.x < NTERM ) {
      sourceShrd[6*threadIdx.x+0] = sourceGlob[begin+6*threadIdx.x+3];
      sourceShrd[6*threadIdx.x+1] = sourceGlob[begin+6*threadIdx.x+4];
      sourceShrd[6*threadIdx.x+2] = sourceGlob[begin+6*threadIdx.x+5];
      sourceShrd[6*threadIdx.x+3] = sourceGlob[begin+6*threadIdx.x+6];
      sourceShrd[6*threadIdx.x+4] = sourceGlob[begin+6*threadIdx.x+7];
      sourceShrd[6*threadIdx.x+5] = sourceGlob[begin+6*threadIdx.x+8];
    }
    __syncthreads();
    int I = 0;
    for( int ix=-1; ix<=1; ++ix ) {
      for( int iy=-1; iy<=1; ++iy ) {
        for( int iz=-1; iz<=1; ++iz, ++I ) {
      // 自分自身のボックス(I=13)は計算しない
      if( ix == 0 && iy == 0 && iz == 0 ) continue; // added by HK for image=0
          if( Iperiodic & (1 << I) ) {
            float3 d;
            d.x = ix * D0;
            d.y = iy * D0;
            d.z = iz * D0;
            d.x += targetGlob[6*itarget+0] - sourceGlob[begin+0];
            d.y += targetGlob[6*itarget+1] - sourceGlob[begin+1];
            d.z += targetGlob[6*itarget+2] - sourceGlob[begin+2];
            gpureal rho,alpha,beta;
            cart2sph(rho,alpha,beta,d.x,d.y,d.z);
            evalLocal(YnmShrd,rho,alpha,factShrd);
            BiotSavartM2L_core(target,beta,factShrd,YnmShrd,sourceShrd);
          }
        }
      }
    }
  }
  itarget = blockIdx.x * THREADS + threadIdx.x;
  targetGlob[6*itarget+0] = target[0];
  targetGlob[6*itarget+1] = target[1];
  targetGlob[6*itarget+2] = target[2];
  targetGlob[6*itarget+3] = target[3];
  targetGlob[6*itarget+4] = target[4];
  targetGlob[6*itarget+5] = target[5];
}
*/

/*
// --- from here 鏡像を core で考慮したM2Lをコメントアウト ---
__device__ void BiotSavartM2L_core_mirror(gpureal *target, gpureal beta, gpureal
*factShrd, gpureal *YnmShrd, gpureal *sourceShrd, gpureal sgnY, gpureal sgnZ) {
    int j = floorf(sqrtf(2*threadIdx.x+0.25)-0.5);
    int k = 0;
    for( int i=0; i<=j; ++i ) k += i;
    k = threadIdx.x - k;
    if( threadIdx.x >= NTERM ) j = k = 0;
    gpureal ajk = ODDEVEN(j) * rsqrtf(factShrd[j-k] * factShrd[j+k]);

    for( int n=0; n<P; ++n ) {
        for( int m=-n; m<0; ++m ) {
            int jnkm = (j + n) * (j + n + 1) / 2 - m + k;
            gpureal ere = cosf((m - k) * beta);
            gpureal eim = sinf((m - k) * beta);
            gpureal anm = rsqrtf(factShrd[n-m] * factShrd[n+m]);
            gpureal cnm = anm * ajk * YnmShrd[jnkm];
            gpureal CnmReal = cnm * ere;
            gpureal CnmImag = cnm * eim;
            int i = n * (n + 1) / 2 - m;

            // 鏡像反転ルールを適用したソース係数
            //gpureal sM0 = sourceShrd[6*i+0] * sgnY * sgnZ;
            //gpureal sM1 = sourceShrd[6*i+1] * sgnY * sgnZ;
            //gpureal sM2 = sourceShrd[6*i+2] * sgnZ;
            //gpureal sM3 = sourceShrd[6*i+3] * sgnZ;
            //gpureal sM4 = sourceShrd[6*i+4] * sgnY;
            //gpureal sM5 = sourceShrd[6*i+5] * sgnY;
            // --- 修正箇所：鏡像の内部構造反転を考慮 ---
            // Z反転による座標反転因子 (-1)^(n+m)
            // ※ Z軸が極座標の基準であるため、(n+m)の奇偶で空間分布が反転します
            gpureal sgnZ_coord = (sgnZ < 0 && (n + m) % 2 != 0) ? -1.0 : 1.0;
            //gpureal sgnZ_coord = 1.0;
            // Y反転による座標反転因子 (虚数部のみ反転)
            // ※ phi -> -phi となるため、sin(m*phi)成分である Imag が反転します
            //gpureal sgnY_imag = (sgnY < 0) ? -1.0 : 1.0;
            //gpureal sgnY_imag = 1.0;
gpureal sgnY_imag = 1.0;
if (sgnY < 0.0) {
    // m の偶数・奇数判定（ビット演算 &1 は abs より安全で高速）
    bool is_even = ((m & 1) == 0);

    if (is_even) {
        sgnY_imag = 1.0;
    } else {
        sgnY_imag = -1.0;
    }

    // m の正負による共役補正
    if (m < 0) {
        sgnY_imag *= -1.0;
    }
}
gpureal sgnY_real = 1.0;
if (sgnY < 0.0) {
    // m が奇数のときだけ実部を反転させてみるテスト
    if (abs(m) % 2 != 0) sgnY_real = -1.0;
}
            // 渦度の鏡像反転ルール ＋ 座標反転ルール を統合
            // gx: sgnY * sgnZ (渦度)
            gpureal sM0 = sourceShrd[6*i+0] * sgnY * sgnZ *
sgnZ_coord*sgnY_real; gpureal sM1 = sourceShrd[6*i+1] * sgnY * sgnZ * sgnZ_coord
* sgnY_imag;
            // gy: sgnZ (渦度)
            gpureal sM2 = sourceShrd[6*i+2] * sgnZ * sgnZ_coord*sgnY_real;
            gpureal sM3 = sourceShrd[6*i+3] * sgnZ * sgnZ_coord * sgnY_imag;
            // gz: sgnY (渦度)
            gpureal sM4 = sourceShrd[6*i+4] * sgnY * sgnZ_coord*sgnY_real;
            gpureal sM5 = sourceShrd[6*i+5] * sgnY * sgnZ_coord * sgnY_imag;

            target[0] += sM0 * CnmReal;
            target[0] += sM1 * CnmImag;
            target[1] += sM0 * CnmImag;
            target[1] -= sM1 * CnmReal;
            target[2] += sM2 * CnmReal;
            target[2] += sM3 * CnmImag;
            target[3] += sM2 * CnmImag;
            target[3] -= sM3 * CnmReal;
            target[4] += sM4 * CnmReal;
            target[4] += sM5 * CnmImag;
            target[5] += sM4 * CnmImag;
            target[5] -= sM5 * CnmReal;

            //target[0] = sM0 * CnmReal + sM1 * CnmImag;
            //target[1] = sM0 * CnmImag - sM1 * CnmReal;
            //target[2] = sM2 * CnmReal + sM3 * CnmImag;
            //target[3] = sM2 * CnmImag - sM3 * CnmReal;
            //target[4] = sM4 * CnmReal + sM5 * CnmImag;
            //target[5] = sM4 * CnmImag - sM5 * CnmReal;

// 特定の条件（例：スレッド0、かつ次数 n=1, m=0 のとき）だけ表示
//if (threadIdx.x == 0 && n == 1 && m == 0) {
//if (threadIdx.x == 0 && n == 1 ) {
//if (threadIdx.x == 0 ) {
//if (threadIdx.x == 0 && n == 0 ) {
    // sgnY, sgnZ は引数にあるのでそのまま使えます
//    printf("[DEBUG]m<0 sgnY:%.1f sgnZ:%.1f | n:%d m:%d | T0:%.3e T2:%.3e
T4:%.3e\n",
//            sgnY, sgnZ, n, m, target[0], target[2], target[4]);
//    printf("[DEBUG]m<0 sgnY:%.1f sgnZ:%.1f | n:%d m:%d | sM0 * CnmReal:%.3e
sM1 * CnmImag:%.3e sM0 * CnmImag:%.3e sM1 * CnmReal:%.3e\n",
//            sgnY, sgnZ, n, m, sM0 * CnmReal, sM1 * CnmImag, sM0 * CnmImag, sM1
* CnmReal);
//    printf("[DEBUG]m<0 sgnY:%.1f sgnZ:%.1f | n:%d m:%d | sM2 * CnmReal:%.3e
sM3 * CnmImag:%.3e sM2 * CnmImag:%.3e sM3 * CnmReal:%.3e\n",
//            sgnY, sgnZ, n, m, sM2 * CnmReal, sM3 * CnmImag, sM2 * CnmImag, sM3
* CnmReal);
//    printf("[DEBUG]m<0 sgnY:%.1f sgnZ:%.1f | n:%d m:%d | sM4 * CnmReal:%.3e
sM5 * CnmImag:%.3e sM4 * CnmImag:%.3e sM5 * CnmReal:%.3e\n",
//            sgnY, sgnZ, n, m, sM4 * CnmReal, sM5 * CnmImag, sM4 * CnmImag, sM5
* CnmReal);
//}
        }
        for( int m=0; m<=n; ++m ) {
            int jnkm = (j + n) * (j + n + 1) / 2 + abs(m - k);
            gpureal ere = cosf((m - k) * beta);
            gpureal eim = sinf((m - k) * beta);
            gpureal anm = rsqrtf(factShrd[n-m] * factShrd[n+m]);
            gpureal cnm = ODDEVEN((abs(k - m) - k - m) / 2);
            cnm *= anm * ajk * YnmShrd[jnkm];
            gpureal CnmReal = cnm * ere;
            gpureal CnmImag = cnm * eim;
            int i = n * (n + 1) / 2 + m;

            // 鏡像反転ルールを適用したソース係数
            //gpureal sM0 = sourceShrd[6*i+0] * sgnY * sgnZ;
            //gpureal sM1 = sourceShrd[6*i+1] * sgnY * sgnZ;
            //gpureal sM2 = sourceShrd[6*i+2] * sgnZ;
            //gpureal sM3 = sourceShrd[6*i+3] * sgnZ;
            //gpureal sM4 = sourceShrd[6*i+4] * sgnY;
            //gpureal sM5 = sourceShrd[6*i+5] * sgnY;
            // --- 修正箇所：鏡像の内部構造反転を考慮 ---
            // Z反転による座標反転因子 (-1)^(n+m)
            // ※ Z軸が極座標の基準であるため、(n+m)の奇偶で空間分布が反転します
            gpureal sgnZ_coord = (sgnZ < 0 && (n + m) % 2 != 0) ? -1.0 : 1.0;
            //gpureal sgnZ_coord = 1.0;
            // Y反転による座標反転因子 (虚数部のみ反転)
            // ※ phi -> -phi となるため、sin(m*phi)成分である Imag が反転します
            //gpureal sgnY_imag = (sgnY < 0) ? -1.0 : 1.0;
            //gpureal sgnY_imag = 1.0;
gpureal sgnY_imag = 1.0;
if (sgnY < 0.0) {
    // m の偶数・奇数判定（ビット演算 &1 は abs より安全で高速）
    bool is_even = ((m & 1) == 0);

    if (is_even) {
        sgnY_imag = 1.0;
    } else {
        sgnY_imag = -1.0;
    }

    // m の正負による共役補正
    if (m < 0) {
        sgnY_imag *= -1.0;
    }
}
gpureal sgnY_real = 1.0;
if (sgnY < 0.0) {
    // m が奇数のときだけ実部を反転させてみるテスト
    if (abs(m) % 2 != 0) sgnY_real = -1.0;
}
            // 渦度の鏡像反転ルール ＋ 座標反転ルール を統合
            // gx: sgnY * sgnZ (渦度)
            gpureal sM0 = sourceShrd[6*i+0] * sgnY * sgnZ *
sgnZ_coord*sgnY_real; gpureal sM1 = sourceShrd[6*i+1] * sgnY * sgnZ * sgnZ_coord
* sgnY_imag;
            // gy: sgnZ (渦度)
            gpureal sM2 = sourceShrd[6*i+2] * sgnZ * sgnZ_coord*sgnY_real;
            gpureal sM3 = sourceShrd[6*i+3] * sgnZ * sgnZ_coord * sgnY_imag;
            // gz: sgnY (渦度)
            gpureal sM4 = sourceShrd[6*i+4] * sgnY * sgnZ_coord*sgnY_real;
            gpureal sM5 = sourceShrd[6*i+5] * sgnY * sgnZ_coord * sgnY_imag;

            target[0] += sM0 * CnmReal;
            target[0] -= sM1 * CnmImag;
            target[1] += sM0 * CnmImag;
            target[1] += sM1 * CnmReal;
            target[2] += sM2 * CnmReal;
            target[2] -= sM3 * CnmImag;
            target[3] += sM2 * CnmImag;
            target[3] += sM3 * CnmReal;
            target[4] += sM4 * CnmReal;
            target[4] -= sM5 * CnmImag;
            target[5] += sM4 * CnmImag;
            target[5] += sM5 * CnmReal;

            //target[0] = sM0 * CnmReal - sM1 * CnmImag;
            //target[1] = sM0 * CnmImag + sM1 * CnmReal;
            //target[2] = sM2 * CnmReal - sM3 * CnmImag;
            //target[3] = sM2 * CnmImag + sM3 * CnmReal;
            //target[4] = sM4 * CnmReal - sM5 * CnmImag;
            //target[5] = sM4 * CnmImag + sM5 * CnmReal;

// 特定の条件（例：スレッド0、かつ次数 n=1, m=0 のとき）だけ表示
//if (threadIdx.x == 0 && n == 1 && m == 0) {
//if (threadIdx.x == 0 && n == 1 ) {
//if (threadIdx.x == 0 ) {
//if (threadIdx.x == 0 && n == 0 ) {
    // sgnY, sgnZ は引数にあるのでそのまま使えます
//    printf("[DEBUG]m>=0 sgnY:%.1f sgnZ:%.1f | n:%d m:%d | T0:%.3e T2:%.3e
T4:%.3e\n",
//            sgnY, sgnZ, n, m, target[0], target[2], target[4]);
//    printf("[DEBUG]m>=0 sgnY:%.1f sgnZ:%.1f | n:%d m:%d | sM0 * CnmReal:%.3e
sM1 * CnmImag:%.3e sM0 * CnmImag:%.3e sM1 * CnmReal:%.3e\n",
//            sgnY, sgnZ, n, m, sM0 * CnmReal, sM1 * CnmImag, sM0 * CnmImag, sM1
* CnmReal);
//    printf("[DEBUG]m>=0 sgnY:%.1f sgnZ:%.1f | n:%d m:%d | sM2 * CnmReal:%.3e
sM3 * CnmImag:%.3e sM2 * CnmImag:%.3e sM3 * CnmReal:%.3e\n",
//            sgnY, sgnZ, n, m, sM2 * CnmReal, sM3 * CnmImag, sM2 * CnmImag, sM3
* CnmReal);
//    printf("[DEBUG]m>=0 sgnY:%.1f sgnZ:%.1f | n:%d m:%d | sM4 * CnmReal:%.3e
sM5 * CnmImag:%.3e sM4 * CnmImag:%.3e sM5 * CnmReal:%.3e\n",
//            sgnY, sgnZ, n, m, sM4 * CnmReal, sM5 * CnmImag, sM4 * CnmImag, sM5
* CnmReal);
//}


        }
    }
}


__global__ void BiotSavartM2L_GPU(int *keysGlob, int *rangeGlob, gpureal
*targetGlob, gpureal *sourceGlob) { int keys = keysGlob[blockIdx.x]; int numList
= rangeGlob[keys]; gpureal D0 = -constDevc[0]; gpureal target[6] = {0, 0, 0, 0,
0, 0};
    __shared__ gpureal sourceShrd[6*THREADS];
    __shared__ gpureal factShrd[2*P];
    __shared__ gpureal YnmShrd[4*NTERM];

    // 壁座標
    gpureal Ymin = fmm_walls[0];
    gpureal Ymax = fmm_walls[1];
    gpureal Zmin = fmm_walls[2];
    gpureal Zmax = fmm_walls[3];

    gpureal sgnY_arr[3] = {1.0, -1.0, -1.0};
    gpureal shiftY_arr[3] = {0.0, 2.0*Ymin, 2.0*Ymax};
    gpureal sgnZ_arr[3] = {1.0, -1.0, -1.0};
    gpureal shiftZ_arr[3] = {0.0, 2.0*Zmin, 2.0*Zmax};

    gpureal fact = 1;
    for( int i=0; i<2*P; ++i ) {
        factShrd[i] = fact;
        fact *= i + 1;
    }
    __syncthreads();

    int itarget0 = blockIdx.x * THREADS; // セル中心座標取得用
    for( int ilist=0; ilist<numList; ++ilist ) {
        int begin     = rangeGlob[keys+3*ilist+1];
        int Iperiodic = rangeGlob[keys+3*ilist+3];
        __syncthreads();
        if( threadIdx.x < NTERM ) {
            sourceShrd[6*threadIdx.x+0] = sourceGlob[begin+6*threadIdx.x+3];
            sourceShrd[6*threadIdx.x+1] = sourceGlob[begin+6*threadIdx.x+4];
            sourceShrd[6*threadIdx.x+2] = sourceGlob[begin+6*threadIdx.x+5];
            sourceShrd[6*threadIdx.x+3] = sourceGlob[begin+6*threadIdx.x+6];
            sourceShrd[6*threadIdx.x+4] = sourceGlob[begin+6*threadIdx.x+7];
            sourceShrd[6*threadIdx.x+5] = sourceGlob[begin+6*threadIdx.x+8];
        }
        __syncthreads();

        int I = 0;
        for( int ix=-1; ix<=1; ++ix ) {
            for( int iy=-1; iy<=1; ++iy ) {
                for( int iz=-1; iz<=1; ++iz, ++I ) {
                    if( Iperiodic & (1 << I) ) {
                        // 鏡像ループ
                        for (int my = 0; my < 3; ++my) {
                            for (int mz = 0; mz < 3; ++mz) {
                                float3 d;
                                d.x = ix * D0;
                                d.y = iy * D0;
                                d.z = iz * D0;
                                // ターゲットセルの座標 - 鏡像ソースセルの座標
                                d.x += targetGlob[6*itarget0+0] -
sourceGlob[begin+0]; d.y += targetGlob[6*itarget0+1] - (sgnY_arr[my] *
sourceGlob[begin+1] + shiftY_arr[my]); d.z += targetGlob[6*itarget0+2] -
(sgnZ_arr[mz] * sourceGlob[begin+2] + shiftZ_arr[mz]);
                                // 周期境界のシフトを一旦計算
                                //gpureal shiftX = ix * D0;
                                //gpureal shiftY = iy * D0;
                                //gpureal shiftZ = iz * D0;

                                // ターゲット座標 - (鏡像処理されたソース座標 +
周期シフト)
                                //d.x = targetGlob[6*itarget0+0] -
(sourceGlob[begin+0] + shiftX);
                                //d.y = targetGlob[6*itarget0+1] -
(sourceGlob[begin+1] * sgnY_arr[my] + shiftY_arr[my] + shiftY);
                                //d.z = targetGlob[6*itarget0+2] -
(sourceGlob[begin+2] * sgnZ_arr[mz] + shiftZ_arr[mz] + shiftZ);
                              //  d.x = (targetGlob[6*itarget0+0] -
sourceGlob[begin+0]) - shiftX;
                              //  d.y = (targetGlob[6*itarget0+1] -
sourceGlob[begin+1] * sgnY_arr[my]) - shiftY_arr[my] - shiftY;
                              //  d.z = (targetGlob[6*itarget0+2] -
sourceGlob[begin+2] * sgnZ_arr[mz]) - shiftZ_arr[mz] - shiftZ;
                                //d.x = (targetGlob[6*itarget0+0] -
sourceGlob[begin+0]) + shiftX;
                                //d.y = (targetGlob[6*itarget0+1] -
sourceGlob[begin+1] * sgnY_arr[my]) - shiftY_arr[my] + shiftY;
                                //d.z = (targetGlob[6*itarget0+2] -
sourceGlob[begin+2] * sgnZ_arr[mz]) - shiftZ_arr[mz] + shiftZ;

                                gpureal rho, alpha, beta;
                                cart2sph(rho, alpha, beta, d.x, d.y, d.z);
//if (itarget0 == 0 && ilist == 0) {
printf("[DEBUG_L] it:%d il:%d I:%2d Iper:%u | ix:%d iy:%d iz:%d my:%d mz:%d |
shiftX:%.3e shiftY:%.3e shiftZ:%.3e | target:%.3e %.3e %.3e | source:%.3e %.3e
%.3e | rho:%.5e\n", itarget0, ilist, I, (unsigned int)Iperiodic, ix, iy, iz, my,
mz, (gpureal)ix*D0, (gpureal)iy*D0, (gpureal)iz*D0, targetGlob[6*itarget0+0],
targetGlob[6*itarget0+1], targetGlob[6*itarget0+2], sourceGlob[begin+0],
sourceGlob[begin+1], sourceGlob[begin+2], rho);
//}
                                evalLocal(YnmShrd, rho, alpha, factShrd);
                                BiotSavartM2L_core_mirror(target, beta,
factShrd, YnmShrd, sourceShrd, sgnY_arr[my], sgnZ_arr[mz]);
                            }
                        }
                    }
                }
            }
        }
    }
    int itarget = blockIdx.x * THREADS + threadIdx.x;
    targetGlob[6*itarget+0] = target[0];
    targetGlob[6*itarget+1] = target[1];
    targetGlob[6*itarget+2] = target[2];
    targetGlob[6*itarget+3] = target[3];
    targetGlob[6*itarget+4] = target[4];
    targetGlob[6*itarget+5] = target[5];
}
// --- to here 鏡像を考慮したM2Lをコメントアウト ---
*/

__device__ void BiotSavartM2P_core(gpureal *target, gpureal r, gpureal theta,
                                   gpureal phi, gpureal *factShrd,
                                   gpureal *sourceShrd) {
  gpureal x = cosf(theta);
  gpureal y = sinf(theta);
  if (fabsf(y) < EPS)
    y = 1 / EPS;
  gpureal s = sqrtf(1 - x * x);
  gpureal spherical[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  gpureal cartesian[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  gpureal fact = 1;
  gpureal pn = 1;
  gpureal rhom = 1 / r;
  for (int m = 0; m < P; ++m) {
    gpureal p = pn;
    int i = m * (m + 1) / 2 + m;
    gpureal ere = cosf(m * phi);
    if (m == 0)
      ere = 0.5;
    gpureal eim = sinf(m * phi);
    gpureal anm = rhom * rsqrtf(factShrd[2 * m]);
    gpureal Ynm = anm * p;
    gpureal p1 = p;
    p = x * (2 * m + 1) * p;
    gpureal YnmTheta = anm * (p - (m + 1) * x * p1) / y;
    gpureal realj = ere * sourceShrd[6 * i + 0] - eim * sourceShrd[6 * i + 1];
    gpureal imagj = eim * sourceShrd[6 * i + 0] + ere * sourceShrd[6 * i + 1];
    spherical[0] -= 2 * (m + 1) / r * Ynm * realj;
    spherical[1] += 2 * YnmTheta * realj;
    spherical[2] -= 2 * m * Ynm * imagj;
    realj = ere * sourceShrd[6 * i + 2] - eim * sourceShrd[6 * i + 3];
    imagj = eim * sourceShrd[6 * i + 2] + ere * sourceShrd[6 * i + 3];
    spherical[3] -= 2 * (m + 1) / r * Ynm * realj;
    spherical[4] += 2 * YnmTheta * realj;
    spherical[5] -= 2 * m * Ynm * imagj;
    realj = ere * sourceShrd[6 * i + 4] - eim * sourceShrd[6 * i + 5];
    imagj = eim * sourceShrd[6 * i + 4] + ere * sourceShrd[6 * i + 5];
    spherical[6] -= 2 * (m + 1) / r * Ynm * realj;
    spherical[7] += 2 * YnmTheta * realj;
    spherical[8] -= 2 * m * Ynm * imagj;
    rhom /= r;
    gpureal rhon = rhom;
    for (int n = m + 1; n < P; ++n) {
      i = n * (n + 1) / 2 + m;
      anm = rhon * rsqrtf(factShrd[n + m] / factShrd[n - m]);
      Ynm = anm * p;
      gpureal p2 = p1;
      p1 = p;
      p = (x * (2 * n + 1) * p1 - (n + m) * p2) / (n - m + 1);
      YnmTheta = anm * ((n - m + 1) * p - (n + 1) * x * p1) / y;
      realj = ere * sourceShrd[6 * i + 0] - eim * sourceShrd[6 * i + 1];
      imagj = eim * sourceShrd[6 * i + 0] + ere * sourceShrd[6 * i + 1];
      spherical[0] -= 2 * (n + 1) / r * Ynm * realj;
      spherical[1] += 2 * YnmTheta * realj;
      spherical[2] -= 2 * m * Ynm * imagj;
      realj = ere * sourceShrd[6 * i + 2] - eim * sourceShrd[6 * i + 3];
      imagj = eim * sourceShrd[6 * i + 2] + ere * sourceShrd[6 * i + 3];
      spherical[3] -= 2 * (n + 1) / r * Ynm * realj;
      spherical[4] += 2 * YnmTheta * realj;
      spherical[5] -= 2 * m * Ynm * imagj;
      realj = ere * sourceShrd[6 * i + 4] - eim * sourceShrd[6 * i + 5];
      imagj = eim * sourceShrd[6 * i + 4] + ere * sourceShrd[6 * i + 5];
      spherical[6] -= 2 * (n + 1) / r * Ynm * realj;
      spherical[7] += 2 * YnmTheta * realj;
      spherical[8] -= 2 * m * Ynm * imagj;
      rhon /= r;
    }
    pn = -pn * fact * s;
    fact += 2;
  }
  sph2cart(r, theta, phi, &spherical[0], &cartesian[0]);
  sph2cart(r, theta, phi, &spherical[3], &cartesian[3]);
  sph2cart(r, theta, phi, &spherical[6], &cartesian[6]);
  target[0] += 0.25 / M_PI * (cartesian[5] - cartesian[7]);
  target[1] += 0.25 / M_PI * (cartesian[6] - cartesian[2]);
  target[2] += 0.25 / M_PI * (cartesian[1] - cartesian[3]);
}

__global__ void BiotSavartM2P_GPU(int *keysGlob, int *rangeGlob,
                                  gpureal *targetGlob, gpureal *sourceGlob) {
  int keys = keysGlob[blockIdx.x];
  int numList = rangeGlob[keys];
  gpureal D0 = -constDevc[0];
  gpureal targetX[3];
  gpureal target[3] = {0, 0, 0};
  __shared__ gpureal sourceShrd[6 * THREADS];
  __shared__ gpureal factShrd[2 * P];
  gpureal fact = 1;
  for (int i = 0; i < 2 * P; ++i) {
    factShrd[i] = fact;
    fact *= i + 1;
  }
  __syncthreads();
  int itarget = blockIdx.x * THREADS + threadIdx.x;
  targetX[0] = targetGlob[6 * itarget + 0];
  targetX[1] = targetGlob[6 * itarget + 1];
  targetX[2] = targetGlob[6 * itarget + 2];
  for (int ilist = 0; ilist < numList; ++ilist) {
    int begin = rangeGlob[keys + 3 * ilist + 1];
    int Iperiodic = rangeGlob[keys + 3 * ilist + 3];
    __syncthreads();
    if (threadIdx.x < NTERM) {
      sourceShrd[6 * threadIdx.x + 0] = sourceGlob[begin + 6 * threadIdx.x + 3];
      sourceShrd[6 * threadIdx.x + 1] = sourceGlob[begin + 6 * threadIdx.x + 4];
      sourceShrd[6 * threadIdx.x + 2] = sourceGlob[begin + 6 * threadIdx.x + 5];
      sourceShrd[6 * threadIdx.x + 3] = sourceGlob[begin + 6 * threadIdx.x + 6];
      sourceShrd[6 * threadIdx.x + 4] = sourceGlob[begin + 6 * threadIdx.x + 7];
      sourceShrd[6 * threadIdx.x + 5] = sourceGlob[begin + 6 * threadIdx.x + 8];
    }
    __syncthreads();
    int I = 0;
    for (int ix = -1; ix <= 1; ++ix) {
      for (int iy = -1; iy <= 1; ++iy) {
        for (int iz = -1; iz <= 1; ++iz, ++I) {
          if (Iperiodic & (1 << I)) {
            float3 d;
            d.x = ix * D0;
            d.y = iy * D0;
            d.z = iz * D0;
            d.x += targetX[0] - sourceGlob[begin + 0];
            d.y += targetX[1] - sourceGlob[begin + 1];
            d.z += targetX[2] - sourceGlob[begin + 2];
            gpureal r, theta, phi;
            cart2sph(r, theta, phi, d.x, d.y, d.z);
            BiotSavartM2P_core(target, r, theta, phi, factShrd, sourceShrd);
          }
        }
      }
    }
  }
  targetGlob[6 * itarget + 0] = target[0];
  targetGlob[6 * itarget + 1] = target[1];
  targetGlob[6 * itarget + 2] = target[2];
}

__device__ inline void BiotSavartP2P_core(gpureal *target, gpureal *targetX,
                                          gpureal *sourceShrd, float3 d,
                                          int i) {
  //  d.x += targetX[0];
  //  d.x -= sourceShrd[7*i+0];
  //  d.y += targetX[1];
  //  d.y -= sourceShrd[7*i+1];
  //  d.z += targetX[2];
  //  d.z -= sourceShrd[7*i+2];
  d.x += targetX[0] - sourceShrd[7 * i + 0];
  d.y += targetX[1] - sourceShrd[7 * i + 1];
  d.z += targetX[2] - sourceShrd[7 * i + 2];

#if 1
  //  gpureal S2 = 2 * sourceShrd[7*i+6] * sourceShrd[7*i+6];
  gpureal R2 = d.x * d.x + d.y * d.y + d.z * d.z + EPS2;
  //  gpureal RS = R2 / S2;
  //  gpureal cutoff = 0.25 / M_PI / R2 / sqrtf(R2) * (erff( sqrtf(RS) )
  //               - sqrtf(4 / M_PI * RS) * expf(-RS));
  // gpureal cutoff = 0.25 / M_PI / R2 / sqrtf(R2);
  // gpureal cutoff = 0.25 / M_PI / R2 / sqrtf(R2);
  gpureal invR = rsqrtf(R2);
  gpureal cutoff = 0.25 / M_PI * invR * invR * invR;
  target[0] +=
      (d.y * sourceShrd[7 * i + 5] - d.z * sourceShrd[7 * i + 4]) * cutoff;
  target[1] +=
      (d.z * sourceShrd[7 * i + 3] - d.x * sourceShrd[7 * i + 5]) * cutoff;
  target[2] +=
      (d.x * sourceShrd[7 * i + 4] - d.y * sourceShrd[7 * i + 3]) * cutoff;
#else
  const gpureal SQRT4PI = M_2_SQRTPI;
  const gpureal FOURPI = 0.25 * M_1_PI;
  gpureal R2 = d.x * d.x + d.y * d.y + d.z * d.z + EPS2;
  gpureal SQRT_R2_1 = rsqrtf(R2);
  gpureal RS = R2 * sourceShrd[7 * i + 6];
  gpureal SQRT_RS = sqrtf(RS);
  gpureal z = SQRT_RS, t, r;
  (t) = 1.0f / (1.0f + 0.5f * (z));
  (r) = (t)*expf(
      -(z) * (z)-1.26551223f +
      (t) *
          (1.00002368f +
           (t) *
               (0.37409196f +
                (t) *
                    (0.09678418f +
                     (t) *
                         (-0.18628806f +
                          (t) *
                              (0.27886807f +
                               (t) * (-1.13520398f +
                                      (t) * (1.48851587f +
                                             (t) * (-0.82215223f +
                                                    (t) * 0.17087277f)))))))));
  gpureal cutoff = FOURPI * SQRT_R2_1 * SQRT_R2_1 * SQRT_R2_1 *
                   (1.0f - r - SQRT4PI * SQRT_RS * expf(-RS));
  gpureal cutoff = FOURPI * SQRT_R2_1 * SQRT_R2_1 * SQRT_R2_1;
  target[0] +=
      (d.y * sourceShrd[7 * i + 5] - d.z * sourceShrd[7 * i + 4]) * cutoff;
  target[1] +=
      (d.z * sourceShrd[7 * i + 3] - d.x * sourceShrd[7 * i + 5]) * cutoff;
  target[2] +=
      (d.x * sourceShrd[7 * i + 4] - d.y * sourceShrd[7 * i + 3]) * cutoff;
#endif
}

__global__ void BiotSavartP2P_GPU(int *keysGlob, int *rangeGlob,
                                  gpureal *targetGlob, gpureal *sourceGlob) {
  int keys = keysGlob[blockIdx.x];
  int numList = rangeGlob[keys];
  gpureal D0 = -constDevc[0];
  int images = int(constDevc[1] + 0.5);
  int range = (pow(3, images) - 1) / 2;
  gpureal targetX[3];
  gpureal target[3] = {0, 0, 0};
  __shared__ gpureal sourceShrd[7 * THREADS];
  int itarget = blockIdx.x * THREADS + threadIdx.x;
  targetX[0] = targetGlob[6 * itarget + 0];
  targetX[1] = targetGlob[6 * itarget + 1];
  targetX[2] = targetGlob[6 * itarget + 2];
  for (int ilist = 0; ilist < numList; ++ilist) {
    int begin = rangeGlob[keys + 3 * ilist + 1];
    int size = rangeGlob[keys + 3 * ilist + 2];
    int Iperiodic = rangeGlob[keys + 3 * ilist + 3];
    for (int iblok = 0; iblok < (size - 1) / THREADS; ++iblok) {
      int isource = begin + iblok * THREADS + threadIdx.x;
      __syncthreads();
      sourceShrd[7 * threadIdx.x + 0] = sourceGlob[7 * isource + 0];
      sourceShrd[7 * threadIdx.x + 1] = sourceGlob[7 * isource + 1];
      sourceShrd[7 * threadIdx.x + 2] = sourceGlob[7 * isource + 2];
      sourceShrd[7 * threadIdx.x + 3] = sourceGlob[7 * isource + 3];
      sourceShrd[7 * threadIdx.x + 4] = sourceGlob[7 * isource + 4];
      sourceShrd[7 * threadIdx.x + 5] = sourceGlob[7 * isource + 5];
      sourceShrd[7 * threadIdx.x + 6] = sourceGlob[7 * isource + 6];
      __syncthreads();
      if (range <= 1) {
        int I = 0;
        for (int ix = -1; ix <= 1; ++ix) {
          for (int iy = -1; iy <= 1; ++iy) {
            for (int iz = -1; iz <= 1; ++iz, ++I) {
              if (Iperiodic & (1 << I)) {
                float3 d;
                d.x = ix * D0;
                d.y = iy * D0;
                d.z = iz * D0;
#pragma unroll 64
                for (int i = 0; i < THREADS; ++i) {
                  BiotSavartP2P_core(target, targetX, sourceShrd, d, i);
                }
              }
            }
          }
        }
      } else {
        int xrange = range * ((Iperiodic & (1 << 22)) != 0);
        int yrange = range * ((Iperiodic & (1 << 16)) != 0);
        int zrange = range * ((Iperiodic & (1 << 14)) != 0);
        for (int ix = -xrange; ix <= xrange; ++ix) {
          for (int iy = -yrange; iy <= yrange; ++iy) {
            for (int iz = -zrange; iz <= zrange; ++iz) {
              float3 d;
              d.x = ix * D0;
              d.y = iy * D0;
              d.z = iz * D0;
#pragma unroll 64
              for (int i = 0; i < THREADS; ++i) {
                BiotSavartP2P_core(target, targetX, sourceShrd, d, i);
              }
            }
          }
        }
      }
    }
    int iblok = (size - 1) / THREADS;
    int isource = begin + iblok * THREADS + threadIdx.x;
    __syncthreads();
    if (threadIdx.x < size - iblok * THREADS) {
      sourceShrd[7 * threadIdx.x + 0] = sourceGlob[7 * isource + 0];
      sourceShrd[7 * threadIdx.x + 1] = sourceGlob[7 * isource + 1];
      sourceShrd[7 * threadIdx.x + 2] = sourceGlob[7 * isource + 2];
      sourceShrd[7 * threadIdx.x + 3] = sourceGlob[7 * isource + 3];
      sourceShrd[7 * threadIdx.x + 4] = sourceGlob[7 * isource + 4];
      sourceShrd[7 * threadIdx.x + 5] = sourceGlob[7 * isource + 5];
      sourceShrd[7 * threadIdx.x + 6] = sourceGlob[7 * isource + 6];
    }
    __syncthreads();
    if (range <= 1) {
      int I = 0;
      for (int ix = -1; ix <= 1; ++ix) {
        for (int iy = -1; iy <= 1; ++iy) {
          for (int iz = -1; iz <= 1; ++iz, ++I) {
            if (Iperiodic & (1 << I)) {
              float3 d;
              d.x = ix * D0;
              d.y = iy * D0;
              d.z = iz * D0;
              for (int i = 0; i < size - iblok * THREADS; ++i) {
                BiotSavartP2P_core(target, targetX, sourceShrd, d, i);
              }
            }
          }
        }
      }
    } else {
      int xrange = range * ((Iperiodic & (1 << 22)) != 0);
      int yrange = range * ((Iperiodic & (1 << 16)) != 0);
      int zrange = range * ((Iperiodic & (1 << 14)) != 0);
      for (int ix = -xrange; ix <= xrange; ++ix) {
        for (int iy = -yrange; iy <= yrange; ++iy) {
          for (int iz = -zrange; iz <= zrange; ++iz) {
            float3 d;
            d.x = ix * D0;
            d.y = iy * D0;
            d.z = iz * D0;
#pragma unroll 64
            for (int i = 0; i < size - iblok * THREADS; ++i) {
              BiotSavartP2P_core(target, targetX, sourceShrd, d, i);
            }
          }
        }
      }
    }
  }
  targetGlob[6 * itarget + 0] = target[0];
  targetGlob[6 * itarget + 1] = target[1];
  targetGlob[6 * itarget + 2] = target[2];
}

/*
// --- 修正版: BiotSavartP2P_core ---
__device__ inline void BiotSavartP2P_core_mirror(
    gpureal *target, gpureal *targetX, gpureal *sourceShrd, float3 d, int i,
    gpureal sgnY, gpureal shiftY, gpureal sgnZ, gpureal shiftZ)
{
//  d.x += targetX[0];
//  d.x -= sourceShrd[7*i+0]; // xは周期境界のみで鏡像反転しない
//  d.y += targetX[1];
//  d.y -= sgnY * sourceShrd[7*i+1] + shiftY; // yの鏡像シフト
//  d.z += targetX[2];
//  d.z -= sgnZ * sourceShrd[7*i+2] + shiftZ; // zの鏡像シフト
// d は ix*D0, iy*D0, iz*D0 が入った状態で渡されるので、足し合わせる
    d.x += targetX[0] - sourceShrd[7*i+0];
    d.y += targetX[1] - (sgnY * sourceShrd[7*i+1] + shiftY);
    d.z += targetX[2] - (sgnZ * sourceShrd[7*i+2] + shiftZ);

#if 1
  gpureal R2 = d.x * d.x + d.y * d.y + d.z * d.z + EPS2;
  gpureal cutoff = 0.25 / M_PI / R2 / sqrtf(R2);
  // 渦度の鏡像反転ルール適用
  // Y壁反射: gx->-gx, gy-> gy, gz->-gz
  // Z壁反射: gx->-gx, gy->-gy, gz-> gz
  //gpureal gx = sourceShrd[7*i+3] * sgnY * sgnZ;
  //gpureal gy = sourceShrd[7*i+4] * sgnZ;
  //gpureal gz = sourceShrd[7*i+5] * sgnY;
  gpureal gx = sourceShrd[7*i+3] * sgnY * sgnZ;
  gpureal gy = sourceShrd[7*i+4] * sgnZ;
  gpureal gz = sourceShrd[7*i+5] * sgnY;

  target[0] += (d.y * gz - d.z * gy) * cutoff;
  target[1] += (d.z * gx - d.x * gz) * cutoff;
  target[2] += (d.x * gy - d.y * gx) * cutoff;
#else
  const gpureal SQRT4PI = M_2_SQRTPI;
  const gpureal FOURPI = 0.25 * M_1_PI;
  gpureal R2 = d.x * d.x + d.y * d.y + d.z * d.z + EPS2;
  gpureal SQRT_R2_1 = rsqrtf(R2);
  gpureal RS = R2 * sourceShrd[7*i+6];
  gpureal SQRT_RS = sqrtf(RS);
  gpureal z = SQRT_RS,t,r;
  (t)=1.0f/(1.0f+0.5f*(z));
  (r)=(t)*expf(-(z)*(z)-1.26551223f+(t)*(1.00002368f+(t)*(0.37409196f+(t)*(0.09678418f+
      (t)*(-0.18628806f+(t)*(0.27886807f+(t)*(-1.13520398f+(t)*(1.48851587f+
      (t)*(-0.82215223f+(t)*0.17087277f)))))))));
  gpureal cutoff = FOURPI * SQRT_R2_1 * SQRT_R2_1 * SQRT_R2_1 * ( 1.0f - r
               - SQRT4PI * SQRT_RS * expf(-RS));
  gpureal cutoff = FOURPI * SQRT_R2_1 * SQRT_R2_1 * SQRT_R2_1;

  gpureal gx = sourceShrd[7*i+3] * sgnY * sgnZ;
  gpureal gy = sourceShrd[7*i+4] * sgnZ;
  gpureal gz = sourceShrd[7*i+5] * sgnY;

  target[0] += (d.y * gz - d.z * gy) * cutoff;
  target[1] += (d.z * gx - d.x * gz) * cutoff;
  target[2] += (d.x * gy - d.y * gx) * cutoff;
#endif
}
*/

/*
// --- 修正版: BiotSavartP2P_GPU ---
__global__ void BiotSavartP2P_FMM_GPU(int *keysGlob, int *rangeGlob, gpureal
*targetGlob, gpureal *sourceGlob) {

  int keys = keysGlob[blockIdx.x];
  int numList = rangeGlob[keys];
  gpureal D0 = -constDevc[0];
  int images = int(constDevc[1]+0.5);

// ====== C++から受け取る壁の座標 ======
  gpureal Ymin = fmm_walls[0];
  gpureal Ymax = fmm_walls[1];
  gpureal Zmin = fmm_walls[2];
  gpureal Zmax = fmm_walls[3];

  // Y方向の反射パターン (0:そのまま, 1:Ymin反射, 2:Ymax反射)
  gpureal sgnY_arr[3] = {1.0, -1.0, -1.0};
  gpureal shiftY_arr[3] = {0.0, 2.0*Ymin, 2.0*Ymax};

  // Z方向の反射パターン (0:そのまま, 1:Zmin反射, 2:Zmax反射)
  gpureal sgnZ_arr[3] = {1.0, -1.0, -1.0};
  gpureal shiftZ_arr[3] = {0.0, 2.0*Zmin, 2.0*Zmax};
  // =====================================

  int range = (pow(3,images) - 1) / 2;
  gpureal targetX[3];
  gpureal target[3] = {0, 0, 0};
  __shared__ gpureal sourceShrd[7*THREADS];
  int itarget = blockIdx.x * THREADS + threadIdx.x;
  targetX[0] = targetGlob[6*itarget+0];
  targetX[1] = targetGlob[6*itarget+1];
  targetX[2] = targetGlob[6*itarget+2];

  for( int ilist=0; ilist<numList; ++ilist ) {
    int begin     = rangeGlob[keys+3*ilist+1];
    int size      = rangeGlob[keys+3*ilist+2];
    int Iperiodic = rangeGlob[keys+3*ilist+3];
    for( int iblok=0; iblok<(size-1)/THREADS; ++iblok ) {
      int isource = begin + iblok * THREADS + threadIdx.x;
      __syncthreads();
      sourceShrd[7*threadIdx.x+0] = sourceGlob[7*isource+0];
      sourceShrd[7*threadIdx.x+1] = sourceGlob[7*isource+1];
      sourceShrd[7*threadIdx.x+2] = sourceGlob[7*isource+2];
      sourceShrd[7*threadIdx.x+3] = sourceGlob[7*isource+3];
      sourceShrd[7*threadIdx.x+4] = sourceGlob[7*isource+4];
      sourceShrd[7*threadIdx.x+5] = sourceGlob[7*isource+5];
      sourceShrd[7*threadIdx.x+6] = sourceGlob[7*isource+6];
      __syncthreads();
      if( range <= 1 ) {
        int I = 0;
        for( int ix=-1; ix<=1; ++ix ) {
          for( int iy=-1; iy<=1; ++iy ) {
            for( int iz=-1; iz<=1; ++iz, ++I ) {
              if( Iperiodic & (1 << I) ) {
                float3 d; d.x = ix * D0; d.y = iy * D0; d.z = iz * D0;
                for (int my = 0; my < 3; ++my) {
                  for (int mz = 0; mz < 3; ++mz) {
#pragma unroll 64
                    for( int i=0; i<THREADS; ++i ) {
                      BiotSavartP2P_core_mirror(target, targetX, sourceShrd, d,
i, sgnY_arr[my], shiftY_arr[my], sgnZ_arr[mz], shiftZ_arr[mz]);
                    }
                  }
                }
              }
            }
          }
        }
      } else {
        int xrange = range * ((Iperiodic & (1 << 22)) != 0);
        int yrange = range * ((Iperiodic & (1 << 16)) != 0);
        int zrange = range * ((Iperiodic & (1 << 14)) != 0);
        for( int ix=-xrange; ix<=xrange; ++ix ) {
          for( int iy=-yrange; iy<=yrange; ++iy ) {
            for( int iz=-zrange; iz<=zrange; ++iz ) {
              float3 d; d.x = ix * D0; d.y = iy * D0; d.z = iz * D0;
              for (int my = 0; my < 3; ++my) {
                for (int mz = 0; mz < 3; ++mz) {
#pragma unroll 64
                  for( int i=0; i<THREADS; ++i ) {
                    BiotSavartP2P_core_mirror(target, targetX, sourceShrd, d, i,
sgnY_arr[my], shiftY_arr[my], sgnZ_arr[mz], shiftZ_arr[mz]);
                  }
                }
              }
            }
          }
        }
      }
    }
    int iblok = (size-1)/THREADS;
    int isource = begin + iblok * THREADS + threadIdx.x;
    __syncthreads();
    if( threadIdx.x < size - iblok * THREADS ) {
      sourceShrd[7*threadIdx.x+0] = sourceGlob[7*isource+0];
      sourceShrd[7*threadIdx.x+1] = sourceGlob[7*isource+1];
      sourceShrd[7*threadIdx.x+2] = sourceGlob[7*isource+2];
      sourceShrd[7*threadIdx.x+3] = sourceGlob[7*isource+3];
      sourceShrd[7*threadIdx.x+4] = sourceGlob[7*isource+4];
      sourceShrd[7*threadIdx.x+5] = sourceGlob[7*isource+5];
      sourceShrd[7*threadIdx.x+6] = sourceGlob[7*isource+6];
    }
    __syncthreads();
    if( range <= 1 ) {
      int I = 0;
      for( int ix=-1; ix<=1; ++ix ) {
        for( int iy=-1; iy<=1; ++iy ) {
          for( int iz=-1; iz<=1; ++iz, ++I ) {
            if( Iperiodic & (1 << I) ) {
              float3 d; d.x = ix * D0; d.y = iy * D0; d.z = iz * D0;
              for (int my = 0; my < 3; ++my) {
                for (int mz = 0; mz < 3; ++mz) {
                  for( int i=0; i<size-iblok*THREADS; ++i ) {
                    BiotSavartP2P_core_mirror(target, targetX, sourceShrd, d, i,
sgnY_arr[my], shiftY_arr[my], sgnZ_arr[mz], shiftZ_arr[mz]);
                  }
                }
              }
            }
          }
        }
      }
    } else {
      int xrange = range * ((Iperiodic & (1 << 22)) != 0);
      int yrange = range * ((Iperiodic & (1 << 16)) != 0);
      int zrange = range * ((Iperiodic & (1 << 14)) != 0);
      for( int ix=-xrange; ix<=xrange; ++ix ) {
        for( int iy=-yrange; iy<=yrange; ++iy ) {
          for( int iz=-zrange; iz<=zrange; ++iz ) {
            float3 d; d.x = ix * D0; d.y = iy * D0; d.z = iz * D0;
            for (int my = 0; my < 3; ++my) {
              for (int mz = 0; mz < 3; ++mz) {
#pragma unroll 64
                for( int i=0; i<size-iblok*THREADS; ++i ) {
                  BiotSavartP2P_core_mirror(target, targetX, sourceShrd, d, i,
sgnY_arr[my], shiftY_arr[my], sgnZ_arr[mz], shiftZ_arr[mz]);
                }
              }
            }
          }
        }
      }
    }
  }
  targetGlob[6*itarget+0] = target[0];
  targetGlob[6*itarget+1] = target[1];
  targetGlob[6*itarget+2] = target[2];
}
*/

// --- 高速化修正版: BiotSavartP2P_core ---
__device__ inline void BiotSavartP2P_core_mirror(
    //   gpureal *target, gpureal *targetX, gpureal *sourceShrd, float3 d, int
    //   i, gpureal sgnY, gpureal shiftY, gpureal sgnZ, gpureal shiftZ)
    gpureal *target, gpureal *targetX, gpureal sx, gpureal sy, gpureal sz,
    gpureal sgx, gpureal sgy, gpureal sgz, float3 d, gpureal sgnY,
    gpureal shiftY, gpureal sgnZ, gpureal shiftZ) {
  //  d.x += targetX[0];
  //  d.x -= sourceShrd[7*i+0]; // xは周期境界のみで鏡像反転しない
  //  d.y += targetX[1];
  //  d.y -= sgnY * sourceShrd[7*i+1] + shiftY; // yの鏡像シフト
  //  d.z += targetX[2];
  //  d.z -= sgnZ * sourceShrd[7*i+2] + shiftZ; // zの鏡像シフト
  // d は ix*D0, iy*D0, iz*D0 が入った状態で渡されるので、足し合わせる
  // d.x += targetX[0] - sourceShrd[7*i+0];
  // d.y += targetX[1] - (sgnY * sourceShrd[7*i+1] + shiftY);
  // d.z += targetX[2] - (sgnZ * sourceShrd[7*i+2] + shiftZ);

  d.x += targetX[0] - sx;
  d.y += targetX[1] - (sgnY * sy + shiftY);
  d.z += targetX[2] - (sgnZ * sz + shiftZ);

#if 1
  gpureal R2 = d.x * d.x + d.y * d.y + d.z * d.z + EPS2;
  // gpureal cutoff = 0.25 / M_PI / R2 / sqrtf(R2);
  gpureal invR = rsqrtf(R2);
  gpureal cutoff = 0.25 / M_PI * invR * invR * invR;
  // 渦度の鏡像反転ルール適用
  // Y壁反射: gx->-gx, gy-> gy, gz->-gz
  // Z壁反射: gx->-gx, gy->-gy, gz-> gz
  // gpureal gx = sourceShrd[7*i+3] * sgnY * sgnZ;
  // gpureal gy = sourceShrd[7*i+4] * sgnZ;
  // gpureal gz = sourceShrd[7*i+5] * sgnY;
  gpureal gx = sgx * sgnY * sgnZ;
  gpureal gy = sgy * sgnZ;
  gpureal gz = sgz * sgnY;

  target[0] += (d.y * gz - d.z * gy) * cutoff;
  target[1] += (d.z * gx - d.x * gz) * cutoff;
  target[2] += (d.x * gy - d.y * gx) * cutoff;
#else
  const gpureal SQRT4PI = M_2_SQRTPI;
  const gpureal FOURPI = 0.25 * M_1_PI;
  gpureal R2 = d.x * d.x + d.y * d.y + d.z * d.z + EPS2;
  gpureal SQRT_R2_1 = rsqrtf(R2);
  gpureal RS = R2 * sourceShrd[7 * i + 6];
  gpureal SQRT_RS = sqrtf(RS);
  gpureal z = SQRT_RS, t, r;
  (t) = 1.0f / (1.0f + 0.5f * (z));
  (r) = (t)*expf(
      -(z) * (z)-1.26551223f +
      (t) *
          (1.00002368f +
           (t) *
               (0.37409196f +
                (t) *
                    (0.09678418f +
                     (t) *
                         (-0.18628806f +
                          (t) *
                              (0.27886807f +
                               (t) * (-1.13520398f +
                                      (t) * (1.48851587f +
                                             (t) * (-0.82215223f +
                                                    (t) * 0.17087277f)))))))));
  gpureal cutoff = FOURPI * SQRT_R2_1 * SQRT_R2_1 * SQRT_R2_1 *
                   (1.0f - r - SQRT4PI * SQRT_RS * expf(-RS));
  gpureal cutoff = FOURPI * SQRT_R2_1 * SQRT_R2_1 * SQRT_R2_1;

  gpureal gx = sourceShrd[7 * i + 3] * sgnY * sgnZ;
  gpureal gy = sourceShrd[7 * i + 4] * sgnZ;
  gpureal gz = sourceShrd[7 * i + 5] * sgnY;

  target[0] += (d.y * gz - d.z * gy) * cutoff;
  target[1] += (d.z * gx - d.x * gz) * cutoff;
  target[2] += (d.x * gy - d.y * gx) * cutoff;
#endif
}

// --- 高速化修正版: BiotSavartP2P_FMM_GPU ---
__global__ void BiotSavartP2P_FMM_GPU(int *keysGlob, int *rangeGlob,
                                      gpureal *targetGlob,
                                      gpureal *sourceGlob) {
  int keys = keysGlob[blockIdx.x];
  int numList = rangeGlob[keys];
  gpureal D0 = -constDevc[0];
  int images = int(constDevc[1] + 0.5);

  gpureal Ymin = fmm_walls[0];
  gpureal Ymax = fmm_walls[1];
  gpureal Zmin = fmm_walls[2];
  gpureal Zmax = fmm_walls[3];

  gpureal sgnY_arr[3] = {1.0, -1.0, -1.0};
  gpureal shiftY_arr[3] = {0.0, 2.0 * Ymin, 2.0 * Ymax};

  gpureal sgnZ_arr[3] = {1.0, -1.0, -1.0};
  gpureal shiftZ_arr[3] = {0.0, 2.0 * Zmin, 2.0 * Zmax};

  int range = (pow(3, images) - 1) / 2;
  gpureal targetX[3];
  gpureal target[3] = {0, 0, 0};
  __shared__ gpureal sourceShrd[7 * THREADS];
  int itarget = blockIdx.x * THREADS + threadIdx.x;

  targetX[0] = targetGlob[6 * itarget + 0];
  targetX[1] = targetGlob[6 * itarget + 1];
  targetX[2] = targetGlob[6 * itarget + 2];

  for (int ilist = 0; ilist < numList; ++ilist) {
    int begin = rangeGlob[keys + 3 * ilist + 1];
    int size = rangeGlob[keys + 3 * ilist + 2];
    int Iperiodic = rangeGlob[keys + 3 * ilist + 3];

    // フルブロックの処理
    for (int iblok = 0; iblok < (size - 1) / THREADS; ++iblok) {
      int isource = begin + iblok * THREADS + threadIdx.x;
      __syncthreads();
      for (int c = 0; c < 7; ++c)
        sourceShrd[7 * threadIdx.x + c] = sourceGlob[7 * isource + c];
      __syncthreads();

      if (range <= 1) {
        int I = 0;
        for (int ix = -1; ix <= 1; ++ix) {
          for (int iy = -1; iy <= 1; ++iy) {
            for (int iz = -1; iz <= 1; ++iz, ++I) {
              if (Iperiodic & (1 << I)) {
                float3 d;
                d.x = ix * D0;
                d.y = iy * D0;
                d.z = iz * D0;
                for (int i = 0; i < THREADS; ++i) {
                  // 1.
                  // この粒子(i)のデータを共有メモリから1回だけレジスタにロード
                  gpureal sx = sourceShrd[7 * i + 0];
                  gpureal sy = sourceShrd[7 * i + 1];
                  gpureal sz = sourceShrd[7 * i + 2];
                  gpureal sgx = sourceShrd[7 * i + 3];
                  gpureal sgy = sourceShrd[7 * i + 4];
                  gpureal sgz = sourceShrd[7 * i + 5];
#pragma unroll
                  for (int my = 0; my < 3; ++my) {
#pragma unroll
                    for (int mz = 0; mz < 3; ++mz) {
                      // BiotSavartP2P_core_mirror(target, targetX, sourceShrd,
                      // d, i, sgnY_arr[my], shiftY_arr[my], sgnZ_arr[mz],
                      // shiftZ_arr[mz]);
                      BiotSavartP2P_core_mirror(target, targetX, sx, sy, sz,
                                                sgx, sgy, sgz, d, sgnY_arr[my],
                                                shiftY_arr[my], sgnZ_arr[mz],
                                                shiftZ_arr[mz]);
                    }
                  }
                }
              }
            }
          }
        }
      } else {
        int xrange = range * ((Iperiodic & (1 << 22)) != 0);
        int yrange = range * ((Iperiodic & (1 << 16)) != 0);
        int zrange = range * ((Iperiodic & (1 << 14)) != 0);
        for (int ix = -xrange; ix <= xrange; ++ix) {
          for (int iy = -yrange; iy <= yrange; ++iy) {
            for (int iz = -zrange; iz <= zrange; ++iz) {
              float3 d;
              d.x = ix * D0;
              d.y = iy * D0;
              d.z = iz * D0;
              for (int i = 0; i < THREADS; ++i) {
                // 1. この粒子(i)のデータを共有メモリから1回だけレジスタにロード
                gpureal sx = sourceShrd[7 * i + 0];
                gpureal sy = sourceShrd[7 * i + 1];
                gpureal sz = sourceShrd[7 * i + 2];
                gpureal sgx = sourceShrd[7 * i + 3];
                gpureal sgy = sourceShrd[7 * i + 4];
                gpureal sgz = sourceShrd[7 * i + 5];
#pragma unroll
                for (int my = 0; my < 3; ++my) {
#pragma unroll
                  for (int mz = 0; mz < 3; ++mz) {
                    // BiotSavartP2P_core_mirror(target, targetX, sourceShrd, d,
                    // i, sgnY_arr[my], shiftY_arr[my], sgnZ_arr[mz],
                    // shiftZ_arr[mz]);
                    BiotSavartP2P_core_mirror(target, targetX, sx, sy, sz, sgx,
                                              sgy, sgz, d, sgnY_arr[my],
                                              shiftY_arr[my], sgnZ_arr[mz],
                                              shiftZ_arr[mz]);
                  }
                }
              }
            }
          }
        }
      }
    }

    // 端数ブロックの処理
    int iblok = (size - 1) / THREADS;
    int isource = begin + iblok * THREADS + threadIdx.x;
    __syncthreads();
    if (threadIdx.x < size - iblok * THREADS) {
      for (int c = 0; c < 7; ++c)
        sourceShrd[7 * threadIdx.x + c] = sourceGlob[7 * isource + c];
    }
    __syncthreads();

    if (range <= 1) {
      int I = 0;
      for (int ix = -1; ix <= 1; ++ix) {
        for (int iy = -1; iy <= 1; ++iy) {
          for (int iz = -1; iz <= 1; ++iz, ++I) {
            if (Iperiodic & (1 << I)) {
              float3 d;
              d.x = ix * D0;
              d.y = iy * D0;
              d.z = iz * D0;
              for (int i = 0; i < size - iblok * THREADS; ++i) {
                // 1. この粒子(i)のデータを共有メモリから1回だけレジスタにロード
                gpureal sx = sourceShrd[7 * i + 0];
                gpureal sy = sourceShrd[7 * i + 1];
                gpureal sz = sourceShrd[7 * i + 2];
                gpureal sgx = sourceShrd[7 * i + 3];
                gpureal sgy = sourceShrd[7 * i + 4];
                gpureal sgz = sourceShrd[7 * i + 5];
#pragma unroll
                for (int my = 0; my < 3; ++my) {
#pragma unroll
                  for (int mz = 0; mz < 3; ++mz) {
                    // BiotSavartP2P_core_mirror(target, targetX, sourceShrd, d,
                    // i, sgnY_arr[my], shiftY_arr[my], sgnZ_arr[mz],
                    // shiftZ_arr[mz]);
                    BiotSavartP2P_core_mirror(target, targetX, sx, sy, sz, sgx,
                                              sgy, sgz, d, sgnY_arr[my],
                                              shiftY_arr[my], sgnZ_arr[mz],
                                              shiftZ_arr[mz]);
                  }
                }
              }
            }
          }
        }
      }
    } else {
      int xrange = range * ((Iperiodic & (1 << 22)) != 0);
      int yrange = range * ((Iperiodic & (1 << 16)) != 0);
      int zrange = range * ((Iperiodic & (1 << 14)) != 0);
      for (int ix = -xrange; ix <= xrange; ++ix) {
        for (int iy = -yrange; iy <= yrange; ++iy) {
          for (int iz = -zrange; iz <= zrange; ++iz) {
            float3 d;
            d.x = ix * D0;
            d.y = iy * D0;
            d.z = iz * D0;
            for (int i = 0; i < size - iblok * THREADS; ++i) {
              // 1. この粒子(i)のデータを共有メモリから1回だけレジスタにロード
              gpureal sx = sourceShrd[7 * i + 0];
              gpureal sy = sourceShrd[7 * i + 1];
              gpureal sz = sourceShrd[7 * i + 2];
              gpureal sgx = sourceShrd[7 * i + 3];
              gpureal sgy = sourceShrd[7 * i + 4];
              gpureal sgz = sourceShrd[7 * i + 5];
#pragma unroll
              for (int my = 0; my < 3; ++my) {
#pragma unroll
                for (int mz = 0; mz < 3; ++mz) {
                  // BiotSavartP2P_core_mirror(target, targetX, sourceShrd, d,
                  // i, sgnY_arr[my], shiftY_arr[my], sgnZ_arr[mz],
                  // shiftZ_arr[mz]);
                  BiotSavartP2P_core_mirror(target, targetX, sx, sy, sz, sgx,
                                            sgy, sgz, d, sgnY_arr[my],
                                            shiftY_arr[my], sgnZ_arr[mz],
                                            shiftZ_arr[mz]);
                }
              }
            }
          }
        }
      }
    }
  }
  targetGlob[6 * itarget + 0] = target[0];
  targetGlob[6 * itarget + 1] = target[1];
  targetGlob[6 * itarget + 2] = target[2];
}

__device__ void BiotSavartL2L_core(gpureal *target, gpureal beta,
                                   gpureal *factShrd, gpureal *YnmShrd,
                                   gpureal *sourceShrd) {
  int j = floorf(sqrtf(2 * threadIdx.x + 0.25) - 0.5);
  int k = 0;
  for (int i = 0; i <= j; ++i)
    k += i;
  k = threadIdx.x - k;
  if (threadIdx.x >= NTERM)
    j = k = 0;
  gpureal ajk = ODDEVEN(j) * rsqrtf(factShrd[j - k] * factShrd[j + k]);
  for (int n = 0; n < P; ++n) {
    for (int m = j + k - n; m < 0; ++m) {
      int nms = n * (n + 1) / 2 - m;
      int jnkm = (n - j) * (n - j) + n - j + m - k;
      gpureal ere = cosf((m - k) * beta);
      gpureal eim = sinf((m - k) * beta);
      gpureal anm = rsqrtf(factShrd[n - m] * factShrd[n + m]);
      gpureal cnm = ODDEVEN(k - n) * ajk / anm * YnmShrd[jnkm];
      gpureal CnmReal = cnm * ere;
      gpureal CnmImag = cnm * eim;
      target[0] += sourceShrd[6 * nms + 0] * CnmReal;
      target[0] += sourceShrd[6 * nms + 1] * CnmImag;
      target[1] += sourceShrd[6 * nms + 0] * CnmImag;
      target[1] -= sourceShrd[6 * nms + 1] * CnmReal;
      target[2] += sourceShrd[6 * nms + 2] * CnmReal;
      target[2] += sourceShrd[6 * nms + 3] * CnmImag;
      target[3] += sourceShrd[6 * nms + 2] * CnmImag;
      target[3] -= sourceShrd[6 * nms + 3] * CnmReal;
      target[4] += sourceShrd[6 * nms + 4] * CnmReal;
      target[4] += sourceShrd[6 * nms + 5] * CnmImag;
      target[5] += sourceShrd[6 * nms + 4] * CnmImag;
      target[5] -= sourceShrd[6 * nms + 5] * CnmReal;
    }
    for (int m = 0; m <= n; ++m) {
      if (n - j >= abs(m - k)) {
        int nms = n * (n + 1) / 2 + m;
        int jnkm = (n - j) * (n - j) + n - j + m - k;
        gpureal ere = cosf((m - k) * beta);
        gpureal eim = sinf((m - k) * beta);
        gpureal anm = rsqrtf(factShrd[n - m] * factShrd[n + m]);
        gpureal cnm = ODDEVEN((m - k - abs(m - k)) / 2 - n);
        cnm *= ajk / anm * YnmShrd[jnkm];
        gpureal CnmReal = cnm * ere;
        gpureal CnmImag = cnm * eim;
        target[0] += sourceShrd[6 * nms + 0] * CnmReal;
        target[0] -= sourceShrd[6 * nms + 1] * CnmImag;
        target[1] += sourceShrd[6 * nms + 0] * CnmImag;
        target[1] += sourceShrd[6 * nms + 1] * CnmReal;
        target[2] += sourceShrd[6 * nms + 2] * CnmReal;
        target[2] -= sourceShrd[6 * nms + 3] * CnmImag;
        target[3] += sourceShrd[6 * nms + 2] * CnmImag;
        target[3] += sourceShrd[6 * nms + 3] * CnmReal;
        target[4] += sourceShrd[6 * nms + 4] * CnmReal;
        target[4] -= sourceShrd[6 * nms + 5] * CnmImag;
        target[5] += sourceShrd[6 * nms + 4] * CnmImag;
        target[5] += sourceShrd[6 * nms + 5] * CnmReal;
      }
    }
  }
}

__global__ void BiotSavartL2L_GPU(int *keysGlob, int *rangeGlob,
                                  gpureal *targetGlob, gpureal *sourceGlob) {
  int keys = keysGlob[blockIdx.x];
  int numList = rangeGlob[keys];
  gpureal target[6] = {0, 0, 0, 0, 0, 0};
  __shared__ gpureal sourceShrd[6 * THREADS];
  __shared__ gpureal factShrd[2 * P];
  __shared__ gpureal YnmShrd[P * P];
  gpureal fact = 1;
  for (int i = 0; i < 2 * P; ++i) {
    factShrd[i] = fact;
    fact *= i + 1;
  }
  __syncthreads();
  int itarget = blockIdx.x * THREADS;
  for (int ilist = 0; ilist < numList; ++ilist) {
    int begin = rangeGlob[keys + 3 * ilist + 1];
    float3 d;
    d.x = targetGlob[6 * itarget + 0] - sourceGlob[begin + 0];
    d.y = targetGlob[6 * itarget + 1] - sourceGlob[begin + 1];
    d.z = targetGlob[6 * itarget + 2] - sourceGlob[begin + 2];
    __syncthreads();
    if (threadIdx.x < NTERM) {
      sourceShrd[6 * threadIdx.x + 0] = sourceGlob[begin + 6 * threadIdx.x + 3];
      sourceShrd[6 * threadIdx.x + 1] = sourceGlob[begin + 6 * threadIdx.x + 4];
      sourceShrd[6 * threadIdx.x + 2] = sourceGlob[begin + 6 * threadIdx.x + 5];
      sourceShrd[6 * threadIdx.x + 3] = sourceGlob[begin + 6 * threadIdx.x + 6];
      sourceShrd[6 * threadIdx.x + 4] = sourceGlob[begin + 6 * threadIdx.x + 7];
      sourceShrd[6 * threadIdx.x + 5] = sourceGlob[begin + 6 * threadIdx.x + 8];
    }
    __syncthreads();
    gpureal rho, alpha, beta;
    cart2sph(rho, alpha, beta, d.x, d.y, d.z);
    evalMultipole(YnmShrd, rho, alpha, factShrd);
    BiotSavartL2L_core(target, beta, factShrd, YnmShrd, sourceShrd);
  }
  itarget = blockIdx.x * THREADS + threadIdx.x;
  targetGlob[6 * itarget + 0] = target[0];
  targetGlob[6 * itarget + 1] = target[1];
  targetGlob[6 * itarget + 2] = target[2];
  targetGlob[6 * itarget + 3] = target[3];
  targetGlob[6 * itarget + 4] = target[4];
  targetGlob[6 * itarget + 5] = target[5];
}

__device__ void BiotSavartL2P_core(gpureal *target, gpureal r, gpureal theta,
                                   gpureal phi, gpureal *factShrd,
                                   gpureal *sourceShrd) {
  gpureal x = cosf(theta);
  gpureal y = sinf(theta);
  if (fabsf(y) < EPS)
    y = 1 / EPS;
  gpureal s = sqrtf(1 - x * x);
  gpureal spherical[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  gpureal cartesian[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  gpureal fact = 1;
  gpureal pn = 1;
  gpureal rhom = 1;
  for (int m = 0; m < P; ++m) {
    gpureal p = pn;
    int i = m * (m + 1) / 2 + m;
    gpureal ere = cosf(m * phi);
    if (m == 0)
      ere = 0.5;
    gpureal eim = sinf(m * phi);
    gpureal anm = rhom * rsqrtf(factShrd[2 * m]);
    gpureal Ynm = anm * p;
    gpureal p1 = p;
    p = x * (2 * m + 1) * p;
    gpureal YnmTheta = anm * (p - (m + 1) * x * p1) / y;
    gpureal realj = ere * sourceShrd[6 * i + 0] - eim * sourceShrd[6 * i + 1];
    gpureal imagj = eim * sourceShrd[6 * i + 0] + ere * sourceShrd[6 * i + 1];
    spherical[0] += 2 * m / r * Ynm * realj;
    spherical[1] += 2 * YnmTheta * realj;
    spherical[2] -= 2 * m * Ynm * imagj;
    realj = ere * sourceShrd[6 * i + 2] - eim * sourceShrd[6 * i + 3];
    imagj = eim * sourceShrd[6 * i + 2] + ere * sourceShrd[6 * i + 3];
    spherical[3] += 2 * m / r * Ynm * realj;
    spherical[4] += 2 * YnmTheta * realj;
    spherical[5] -= 2 * m * Ynm * imagj;
    realj = ere * sourceShrd[6 * i + 4] - eim * sourceShrd[6 * i + 5];
    imagj = eim * sourceShrd[6 * i + 4] + ere * sourceShrd[6 * i + 5];
    spherical[6] += 2 * m / r * Ynm * realj;
    spherical[7] += 2 * YnmTheta * realj;
    spherical[8] -= 2 * m * Ynm * imagj;
    rhom *= r;
    gpureal rhon = rhom;
    for (int n = m + 1; n < P; ++n) {
      i = n * (n + 1) / 2 + m;
      anm = rhon * rsqrtf(factShrd[n + m] / factShrd[n - m]);
      Ynm = anm * p;
      gpureal p2 = p1;
      p1 = p;
      p = (x * (2 * n + 1) * p1 - (n + m) * p2) / (n - m + 1);
      YnmTheta = anm * ((n - m + 1) * p - (n + 1) * x * p1) / y;
      realj = ere * sourceShrd[6 * i + 0] - eim * sourceShrd[6 * i + 1];
      imagj = eim * sourceShrd[6 * i + 0] + ere * sourceShrd[6 * i + 1];
      spherical[0] += 2 * n / r * Ynm * realj;
      spherical[1] += 2 * YnmTheta * realj;
      spherical[2] -= 2 * m * Ynm * imagj;
      realj = ere * sourceShrd[6 * i + 2] - eim * sourceShrd[6 * i + 3];
      imagj = eim * sourceShrd[6 * i + 2] + ere * sourceShrd[6 * i + 3];
      spherical[3] += 2 * n / r * Ynm * realj;
      spherical[4] += 2 * YnmTheta * realj;
      spherical[5] -= 2 * m * Ynm * imagj;
      realj = ere * sourceShrd[6 * i + 4] - eim * sourceShrd[6 * i + 5];
      imagj = eim * sourceShrd[6 * i + 4] + ere * sourceShrd[6 * i + 5];
      spherical[6] += 2 * n / r * Ynm * realj;
      spherical[7] += 2 * YnmTheta * realj;
      spherical[8] -= 2 * m * Ynm * imagj;
      rhon *= r;
    }
    pn = -pn * fact * s;
    fact += 2;
  }
  sph2cart(r, theta, phi, &spherical[0], &cartesian[0]);
  sph2cart(r, theta, phi, &spherical[3], &cartesian[3]);
  sph2cart(r, theta, phi, &spherical[6], &cartesian[6]);
  target[0] += 0.25 / M_PI * (cartesian[5] - cartesian[7]);
  target[1] += 0.25 / M_PI * (cartesian[6] - cartesian[2]);
  target[2] += 0.25 / M_PI * (cartesian[1] - cartesian[3]);
}

__global__ void BiotSavartL2P_GPU(int *keysGlob, int *rangeGlob,
                                  gpureal *targetGlob, gpureal *sourceGlob) {
  int keys = keysGlob[blockIdx.x];
  int numList = rangeGlob[keys];
  gpureal targetX[3];
  gpureal target[3] = {0, 0, 0};
  __shared__ gpureal sourceShrd[6 * THREADS];
  __shared__ gpureal factShrd[2 * P];
  gpureal fact = 1;
  for (int i = 0; i < 2 * P; ++i) {
    factShrd[i] = fact;
    fact *= i + 1;
  }
  __syncthreads();
  int itarget = blockIdx.x * THREADS + threadIdx.x;
  targetX[0] = targetGlob[6 * itarget + 0];
  targetX[1] = targetGlob[6 * itarget + 1];
  targetX[2] = targetGlob[6 * itarget + 2];

  for (int ilist = 0; ilist < numList; ++ilist) {
    int begin = rangeGlob[keys + 3 * ilist + 1];
    float3 d;
    d.x = targetX[0] - sourceGlob[begin + 0];
    d.y = targetX[1] - sourceGlob[begin + 1];
    d.z = targetX[2] - sourceGlob[begin + 2];
    __syncthreads();
    if (threadIdx.x < NTERM) {
      sourceShrd[6 * threadIdx.x + 0] = sourceGlob[begin + 6 * threadIdx.x + 3];
      sourceShrd[6 * threadIdx.x + 1] = sourceGlob[begin + 6 * threadIdx.x + 4];
      sourceShrd[6 * threadIdx.x + 2] = sourceGlob[begin + 6 * threadIdx.x + 5];
      sourceShrd[6 * threadIdx.x + 3] = sourceGlob[begin + 6 * threadIdx.x + 6];
      sourceShrd[6 * threadIdx.x + 4] = sourceGlob[begin + 6 * threadIdx.x + 7];
      sourceShrd[6 * threadIdx.x + 5] = sourceGlob[begin + 6 * threadIdx.x + 8];
    }
    __syncthreads();
    gpureal r, theta, phi;
    cart2sph(r, theta, phi, d.x, d.y, d.z);
    BiotSavartL2P_core(target, r, theta, phi, factShrd, sourceShrd);
  }
  targetGlob[6 * itarget + 0] = target[0];
  targetGlob[6 * itarget + 1] = target[1];
  targetGlob[6 * itarget + 2] = target[2];
}

// --- added from here
// --- 追加：壁の座標をGPUの定数メモリに直接転送する関数 ---
void Kernel::set_wall_constants_GPU(gpureal ymin, gpureal ymax, gpureal zmin,
                                    gpureal zmax) {
  gpureal walls[4] = {ymin, ymax, zmin, zmax};
  // constDevc ではなく、絶対に上書きされない fmm_walls に転送！
  cudaMemcpyToSymbol(fmm_walls, walls, 4 * sizeof(gpureal));
}
// --- added to here

void Kernel::BiotSavartFinal() {}

#include "gpu.h"

CALL_GPU(BiotSavartP2M, P2M GPUkernel);
CALL_GPU(BiotSavartM2M, M2M GPUkernel);
CALL_GPU(BiotSavartM2L, M2L GPUkernel);
CALL_GPU(BiotSavartM2P, M2P GPUkernel);
CALL_GPU(BiotSavartP2P, P2P GPUkernel);
CALL_GPU(BiotSavartL2L, L2L GPUkernel);
CALL_GPU(BiotSavartL2P, L2P GPUkernel);
CALL_GPU(BiotSavartP2P_FMM, P2P_FMM GPUkernel); // added by HK
