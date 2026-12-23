include ../Makefile.include

OBJ = \
	const.o \
	func.o \
	adjacent.o \
	mk_ring.o \
	pt_into_box.o \
	rm_small_vor.o \
	read.o \
	tt_nn.o rm_pt.o \
	mles.o \
	init.o \
	translate.o \
	adjust.o \
	img_vor.o \
	mpi.o \
	profiles.o \
	fmm_nodes.o \
	RK.o \
	add_or_rm_pt.o \
	config.o \
	cuda-c.o \
	rcn_vor.o rcn_box.o rcn.o \
	bndchk.o \
	fric_mod.o \
	main.o
TARGET = v.exe

# for PGI fortran
#FFLAGS = -fastsse
#OFLAGS = -mp
#DFLAGS = -C

# for Intel fortran + OpenMPI
#FFLAGS = -O0 -CB -fpe0 -traceback
##FFLAGS = -unroll2
# for FFTW
#FFLAGS = -unroll2 -mcmodel=large -shared-intel -I/usr/local/include -lfftw3 -lfftw3_omp -L/usr/local/lib
##FFLAGS = -unroll2 -mcmodel=large -shared-intel -I/usr/local/include -lfftw3 -lfftw3_omp -L/usr/local/lib 
#OFLAGS = -openmp -openmp-report2
##OFLAGS = -qopenmp
#DFLAGS = -check all -warn all -std -fpe0 -ftrapuv -traceback -g -O0
#DFLAGS = -CB -traceback -g -O0

# for GNU fortran
FFLAGS = -I/usr/local/include -I$(CPATH) -lfftw3 -lfftw3_omp -L/usr/local/lib
#FFLAGS = -fcheck=all, -I/usr/local/include -I$(CPATH) -lfftw3 -lfftw3_omp -L/usr/local/lib
##OFLAGS = -qopenmp


#MFLAGS = -module mod
#FC = mpif90

.SUFFIXES:
.SUFFIXES: .f .f90 .cu .o

.f90.o:
	$(FC) -c $(FFLAGS) $(MFLAGS) $(OFLAGS) $(DFLAGS) $<

$(TARGET): $(OBJ) lib_serial
#	$(FC) $(FFLAGS) $(OFLAGS) $(DFLAGS) $(OBJ) $(LFLAGS) -o $(TARGET)
#	ar -cr libfmm.a serial_wrapper_ij.o $(OBJECT)
#	ranlib libfmm.a
#	$(FC) $? -L. -lfmm $(LFLAGS) -o $(TARGET)
# for FFTW
	$(FC) $(OBJ) -L../wrapper -lfmm $(LFLAGS) -o $(TARGET) -I/usr/local/include -lfftw3 -lfftw3_omp -L/usr/local/lib

# FMM library that builds the wall mirrors
.PHONY: lib_serial
lib_serial:
	$(MAKE) -C ../wrapper lib_serial


adjacent.o	: adjacent.f90 const.f90
profiles.o	: const.f90 profiles.f90
adjust.o	: adjust.f90 const.f90
add_or_rm_pt.o	: add_or_rm_pt.f90 rm_pt.f90 \
		func.f90 adjust.f90 rm_small_vor.f90 \
		const.f90
bndchk.o	: bndchk.f90 img_vor.f90 read.f90 \
		func.f90 tt_nn.f90 const.f90
config.o	: config.f90 adjust.f90 mk_ring.f90 \
		mk_line.f90 pt_into_box.f90 read.f90 const.f90
const.o		: const.f90
func.o		: func.f90 const.f90
fmm_nodes.o	: fmm_nodes.f90 func.f90 mpi.f90 const.f90
fric_mod.o		: fric_mod.f90 fmm_nodes.f90 const.f90 RK.f90 func.f90 tt_nn.f90 adjacent.f90 
img_vor.o	: img_vor.f90 const.f90
init.o		: init.f90 const.f90
main.o		: main.f90 add_or_rm_pt.f90 RK.f90 \
		read.f90 init.f90 config.f90 rcn.f90 \
#		bndchk.f90 const.f90 pt_into_box.f90 \
		bndchk.f90 const.f90 pt_into_box.f90 adjust.f90 \
		mpi.f90 img_vor.f90 profiles.f90
mk_ring.o	: mk_ring.f90 const.f90
mk_line.o	: mk_line.f90 const.f90
mpi.o		: mpi.f90 const.f90
mles.o		: mles.f90 mpi.f90
pt_into_box.o	: pt_into_box.f90 const.f90
rcn.o		: rcn.f90 rcn_vor.f90 translate.f90 \
		pt_into_box.f90 rm_small_vor.f90 const.f90
rcn_box.o	: rcn_box.f90 adjacent.f90 adjust.f90 const.f90
rcn_vor.o	: rcn_vor.f90 rm_pt.f90 mpi.f90 adjust.f90 const.f90 cuda-c.cu
read.o		: read.f90 const.f90
rm_pt.o		: rm_pt.f90 const.f90
rm_small_vor.o	: rm_small_vor.f90 adjacent.f90 const.f90
RK.o		: RK.f90 fmm_nodes.f90 mpi.f90 adjust.f90 img_vor.f90 \
		translate.f90 tt_nn.f90 func.f90 const.f90 profiles.f90 
translate.o	: translate.f90 const.f90
tt_nn.o		: tt_nn.f90 const.f90
