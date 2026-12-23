#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <cuda.h>
#include <cuda_runtime.h>


__global__ void find_rcn_point_cudac
(int np, int i1peri2max, double hmin, double *box1, double *box2, double *ss_d, int *cn_d, int *ii_i1i2)
{
    double ss1a[3], ss1b[3], ss2a[3], ss2b[3], ss1[3], ss2[3];
    double a,b,c,d,e,f,det,lambda1,lambda2,dist;
    double tny = 1.0e-8;
    double zero = 0.0e0;
    double half = 0.5e0;
    double one = 1.0e0;
    int    lg1, lg2; // logical lg1, lg2, lg3, lg4
    double lg3, lg4; // logical lg1, lg2, lg3, lg4

    //find reconnection point
    int i1 = blockIdx.x*blockDim.x + threadIdx.x;
    if( i1 < np ) {
      int k=0;
      for(int i2=i1+1; i2<=np-1; i2++) {
        if((cn_d[2*i1]!=i2+1 && cn_d[2*i1+1]!=i2+1) && cn_d[2*i1+1]>0 && cn_d[2*i2+1]>0) {
          int i1p = cn_d[2*i1+1]-1; // i1p = cn_d(2,i1)
          int i2p = cn_d[2*i2+1]-1; // i2p = cn_d(2,i2)
          ss1a[0] = ss_d[3*i1+0];  // ss1a(1:3) = ss_d(1:3,i1)
          ss1a[1] = ss_d[3*i1+1];  // ss1a(1:3) = ss_d(1:3,i1)
          ss1a[2] = ss_d[3*i1+2];  // ss1a(1:3) = ss_d(1:3,i1)
          ss1b[0] = ss_d[3*i1p+0]; // ss1b(1:3) = ss_d(1:3,i1p)
          ss1b[1] = ss_d[3*i1p+1]; // ss1b(1:3) = ss_d(1:3,i1p)
          ss1b[2] = ss_d[3*i1p+2]; // ss1b(1:3) = ss_d(1:3,i1p)
          ss2a[0] = ss_d[3*i2+0];  // ss2a(1:3) = ss_d(1:3,i2)
          ss2a[1] = ss_d[3*i2+1];  // ss2a(1:3) = ss_d(1:3,i2)
          ss2a[2] = ss_d[3*i2+2];  // ss2a(1:3) = ss_d(1:3,i2)
          ss2b[0] = ss_d[3*i2p+0]; // ss2b(1:3) = ss_d(1:3,i2p)
          ss2b[1] = ss_d[3*i2p+1]; // ss2b(1:3) = ss_d(1:3,i2p)
          ss2b[2] = ss_d[3*i2p+2]; // ss2b(1:3) = ss_d(1:3,i2p)
          for(int j=0; j<=2; j++){
            if(fabs(ss1b[j]-ss1a[j])>box1[j]) {
              ss1b[j] = ss1b[j] - fabs(box2[j])*((ss1b[j]-ss1a[j])/fabs(ss1b[j]-ss1a[j]));
              //ss1b(j) = ss1b(j) - sign(box2(j),ss1b(j)-ss1a(j));
            }
            if(fabs(ss2b[j]-ss2a[j])>box1[j]) {
              ss2b[j] = ss2b[j] - fabs(box2[j])*((ss2b[j]-ss2a[j])/fabs(ss2b[j]-ss2a[j]));
              //ss2b(j) = ss2b(j) - sign(box2(j),ss2b(j)-ss2a(j));
            }
          }
          a  = (ss1b[0]-ss1a[0])*(ss1b[0]-ss1a[0])
             + (ss1b[1]-ss1a[1])*(ss1b[1]-ss1a[1])
             + (ss1b[2]-ss1a[2])*(ss1b[2]-ss1a[2]); // a  = sum((ss1b-ss1a)*(ss1b-ss1a))
          b  = (ss2b[0]-ss2a[0])*(ss1a[0]-ss1b[0])
             + (ss2b[1]-ss2a[1])*(ss1a[1]-ss1b[1])
             + (ss2b[2]-ss2a[2])*(ss1a[2]-ss1b[2]); // b  = sum((ss2b-ss2a)*(ss1a-ss1b))
          c  = b;                                   // !sum((ss1b-ss1a)*(ss2a-ss2b))
          d  = (ss2b[0]-ss2a[0])*(ss2b[0]-ss2a[0])
             + (ss2b[1]-ss2a[1])*(ss2b[1]-ss2a[1])
             + (ss2b[2]-ss2a[2])*(ss2b[2]-ss2a[2]); // d  = sum((ss2b-ss2a)*(ss2b-ss2a))
          e  = (ss2a[0]-ss1a[0])*(ss1b[0]-ss1a[0])
             + (ss2a[1]-ss1a[1])*(ss1b[1]-ss1a[1])
             + (ss2a[2]-ss1a[2])*(ss1b[2]-ss1a[2]); // e  = sum((ss2a-ss1a)*(ss1b-ss1a))
          f  = (ss1a[0]-ss2a[0])*(ss2b[0]-ss2a[0])
             + (ss1a[1]-ss2a[1])*(ss2b[1]-ss2a[1])
             + (ss1a[2]-ss2a[2])*(ss2b[2]-ss2a[2]); // f  = sum((ss1a-ss2a)*(ss2b-ss2a))
          det = a*d-b*c;
          if(det > tny*a*d) {
            lambda1 = (d*e-b*f)/det;
            lambda2 = (a*f-c*e)/det;
          } else{
            lambda1 = half;
            lambda2 = half;
          }
          lambda1 = max(min(lambda1,one),zero);
          lambda2 = max(min(lambda2,one),zero);
          ss1[0]  = (one-lambda1)*ss1a[0]+lambda1*ss1b[0];
          ss1[1]  = (one-lambda1)*ss1a[1]+lambda1*ss1b[1];
          ss1[2]  = (one-lambda1)*ss1a[2]+lambda1*ss1b[2];
          ss2[0]  = (one-lambda2)*ss2a[0]+lambda2*ss2b[0];
          ss2[1]  = (one-lambda2)*ss2a[1]+lambda2*ss2b[1];
          ss2[2]  = (one-lambda2)*ss2a[2]+lambda2*ss2b[2];
          dist = sqrt((ss1[0]-ss2[0])*(ss1[0]-ss2[0])
                     +(ss1[1]-ss2[1])*(ss1[1]-ss2[1])
                     +(ss1[2]-ss2[2])*(ss1[2]-ss2[2]));
          if(dist < hmin) {
            lg1 = cn_d[2*i1]<0 && cn_d[2*cn_d[2*i2+1]+1]<0; // lg1,lg2 : true if reconnection between vortex legs
            lg2 = cn_d[2*i2]<0 && cn_d[2*cn_d[2*i1+1]*1]<0; // lg3,lg4 : true if reconnection between vortex lines
            lg3 = lambda1>zero && lambda1<one;
            lg4 = lambda2>zero && lambda2<one;
            if (lg1 || lg2 || (lg3 && lg4)) {
              ii_i1i2[i1peri2max*i1+k] = i2+1;
              k = k+1;
            }
          }
        }
      }
    }
}

// function called from rcn_vor.f90
extern "C" void find_rcn_point_cuda_wrapper_
(int *np, int *i1peri2maxc, double *chmin, double *cbox1, double *cbox2, double *css, int *ccn, int *cii_i1i2)
{

   int N = *np;        // N threads on GPU
   int num_t = 64;     // num_t : number of threads for threadIdx.x
   dim3 threads(num_t,1,1);
   dim3 blocks(N/num_t+1,1,1);

   int i1peri2max = *i1peri2maxc;
   double hmin = *chmin;        // set criteria of distance of reconnection: dist < hmin
   double  *cbox1_d, *cbox2_d, *css_d;  // declare GPU vector copies
   int  *ccn_d, *ii_i1i2_d;  // declare GPU vector copies

//printf("-- N %d\n",N);
//printf("-- (N/num_t)*num_t+num_t %d\n",(N/num_t)*num_t+num_t);


   // Allocate memory on GPU
   cudaMalloc( (void **)&cbox1_d,   sizeof(double) * 3 );
   cudaMalloc( (void **)&cbox2_d,   sizeof(double) * 3 );
   cudaMalloc( (void **)&css_d,     sizeof(double) * 3*N );
   cudaMalloc( (void **)&ccn_d,     sizeof(int) * 2*N );
   cudaMalloc( (void **)&ii_i1i2_d, sizeof(int) * i1peri2max*N );

   // copy vectors from CPU to GPU
   cudaMemcpy( cbox1_d, cbox1, sizeof(double) * 3, cudaMemcpyHostToDevice );
   cudaMemcpy( cbox2_d, cbox2, sizeof(double) * 3, cudaMemcpyHostToDevice );
   cudaMemcpy( css_d,   css,   sizeof(double) * 3*N, cudaMemcpyHostToDevice );
   cudaMemcpy( ccn_d,   ccn,   sizeof(int) * 2*N, cudaMemcpyHostToDevice );
   cudaMemcpy( ii_i1i2_d, cii_i1i2, sizeof(int) * i1peri2max*N, cudaMemcpyHostToDevice );

   // call function on GPU
   find_rcn_point_cudac<<< blocks, threads >>>
(N,i1peri2max,hmin,cbox1_d,cbox2_d,css_d,ccn_d,ii_i1i2_d);

   // copy vectors back from GPU to CPU
   cudaMemcpy( cbox1, cbox1_d, sizeof(double) * 3, cudaMemcpyDeviceToHost );
   cudaMemcpy( cbox2, cbox2_d, sizeof(double) * 3, cudaMemcpyDeviceToHost );
   cudaMemcpy( css,   css_d,   sizeof(double) * 3*N, cudaMemcpyDeviceToHost );
   cudaMemcpy( ccn,   ccn_d,   sizeof(int) * 2*N, cudaMemcpyDeviceToHost );
   cudaMemcpy( cii_i1i2, ii_i1i2_d, sizeof(int) * i1peri2max*N, cudaMemcpyDeviceToHost );

   // free GPU memory
   cudaFree(cbox1_d);
   cudaFree(cbox2_d);
   cudaFree(css_d);
   cudaFree(ccn_d);
   cudaFree(ii_i1i2_d);

//FILE *outputfile;
//outputfile = fopen("fort.211", "w");
//for(int j=0; j<=2*N-1; j++){
// fprintf(outputfile, "%d\n", ccn[j]);
//}
//FILE *outputfile2;
//outputfile2 = fopen("fort.212", "w");
//for(int j=0; j<=N*i1peri2max-1; j++){
// fprintf(outputfile2, "%d\n", cii_i1i2[j]);
//}
//FILE *outputfile3;
//outputfile3 = fopen("fort.213", "w");
//for(int j=0; j<=N-1; j++){
// fprintf(outputfile3, "%e\n", ssi[j]);
//}

   return;
}
