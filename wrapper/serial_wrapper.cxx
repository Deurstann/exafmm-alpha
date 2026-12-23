// types.h must come before kernel.h (via serialfmm.h) to define MPIRANK and
// MPISIZE here.
#include "types.h"

#include "serialfmm.h"
#include <cstdlib>

SerialFMM *FMM;

// Print the timers of each call if the environment variable FMM_PRINT_TIMERS is set.
static const bool printNow = getenv("FMM_PRINT_TIMERS") != NULL;

extern "C" void fmm_init_(int &images, int *imageDim) {
  FMM = new SerialFMM;
  FMM->setKernel("BiotSavart");
  FMM->initialize();
  FMM->segmentSources = true; // Bodies are vortex nodes
  FMM->IMAGES = images;
  for (int d = 0; d < 3; d++)
    FMM->IMAGEDIM[d] = imageDim[d];
  FMM->THETA = 1 / sqrtf(4);
}

extern "C" void fmm_finalize_() {
  FMM->finalize();
  delete FMM;
}

extern "C" void fmm_biot_savart_(int &numBodies, double *x, double *g,
                                 double *u) {
  FMM->startTimer("Set bodies   ");
  Bodies bodies(numBodies);
  B_iter B = bodies.begin();
  for (int b = 0; b < numBodies; b++, B++) {
    B->IBODY = b;
    B->IPROC = 0;
    for (int d = 0; d < 3; d++) {
      B->X[d] = x[3 * b + d];
      B->SRC[d] = g[3 * b + d];
    }
    B->SRC[3] = 1e-6;
    B->TRG = 0;
  }
  FMM->stopTimer("Set bodies   ", printNow);

  // --- added by HK from here
  // ★ 追加: 全ボディ数と参照テーブルの初期化
  FMM->global_numBodies = numBodies;
  FMM->ss.assign(numBodies, std::vector<double>(3));
  FMM->cn.assign(numBodies, std::vector<int>(2));

  B = bodies.begin();
  for (int b = 0; b < numBodies; b++, B++) {
    // 座標のコピー
    FMM->ss[b][0] = B->X[0];
    FMM->ss[b][1] = B->X[1];
    FMM->ss[b][2] = B->X[2];
    // 接続情報のコピー (SRC[0], SRC[1] に入っていると仮定)
    FMM->cn[b][0] = (int)B->SRC[0];
    FMM->cn[b][1] = (int)B->SRC[1];
  }
  // --- added by HK to here
  for (B = bodies.begin(); B != bodies.end(); ++B) {
    for (int d = 0; d < 3; d++) {
      B->X[d] *= global_trans_fmm_box;
    }
  }

  FMM->startTimer("Set domain   ");
  FMM->setDomain(bodies);
  FMM->stopTimer("Set domain   ", printNow);

  FMM->startTimer("Build tree   ");
  Cells cells;
  FMM->bottomup(bodies, cells);
  FMM->stopTimer("Build tree   ", printNow);

  FMM->startTimer("Traversal    ");
  Cells jcells = cells;
  FMM->downward(cells, jcells, 1);
  FMM->stopTimer("Traversal    ", printNow);

  FMM->startTimer("Get bodies   ");
  B = bodies.begin();
  for (int b = 0; b < numBodies; b++, B++) {
    for (int d = 0; d < 3; d++) {
      u[3 * B->IBODY + d] = B->TRG[d];
    }
  }
  FMM->stopTimer("Get bodies   ", printNow);
}

extern "C" void direct_biot_savart_(int &numBodies, double *x, double *g,
                                    double *u) {
  FMM->startTimer("Set bodies   ");
  Bodies bodies(numBodies);
  B_iter B = bodies.begin();
  for (int b = 0; b < numBodies; b++, B++) {
    B->IBODY = b;
    B->IPROC = 0;
    for (int d = 0; d < 3; d++) {
      B->X[d] = x[3 * b + d];
      B->SRC[d] = g[3 * b + d];
    }
    B->SRC[3] = 1e-6;
    B->TRG = 0;
  }
  FMM->stopTimer("Set bodies   ", printNow);

  // --- added by HK from here
  // ★ 追加: 全ボディ数と参照テーブルの初期化
  FMM->global_numBodies = numBodies;
  FMM->ss.assign(numBodies, std::vector<double>(3));
  FMM->cn.assign(numBodies, std::vector<int>(2));

  B = bodies.begin();
  for (int b = 0; b < numBodies; b++, B++) {
    // 座標のコピー
    FMM->ss[b][0] = B->X[0];
    FMM->ss[b][1] = B->X[1];
    FMM->ss[b][2] = B->X[2];
    // 接続情報のコピー (SRC[0], SRC[1] に入っていると仮定)
    FMM->cn[b][0] = (int)B->SRC[0];
    FMM->cn[b][1] = (int)B->SRC[1];
  }
  // --- added by HK to here
  for (B = bodies.begin(); B != bodies.end(); ++B) {
    for (int d = 0; d < 3; d++) {
      B->X[d] *= global_trans_fmm_box;
    }
  }

  FMM->startTimer("Set domain   ");
  FMM->setDomain(bodies);
  FMM->stopTimer("Set domain   ", printNow);

  FMM->startTimer("Direct sum   ");
  Bodies jbodies = bodies;
  FMM->evalP2P(bodies, jbodies);
  FMM->stopTimer("Direct sum   ", printNow);

  FMM->startTimer("Get bodies   ");
  B = bodies.begin();
  for (int b = 0; b < numBodies; b++, B++) {
    for (int d = 0; d < 3; d++) {
      u[3 * B->IBODY + d] = B->TRG[d];
    }
  }
  FMM->stopTimer("Get bodies   ", printNow);
}
