F95    = gfortran
#F95    = gfortran-mp-11
FFLAGS = -Jmod -fPIC -ffree-line-length-512
#FFLAGS = -Jmod -fPIC -ffree-line-length-512 -fcheck=bounds
#FFLAGS = -Jmod -fPIC -ffree-line-length-512 -Wall -fcheck=all  
#FFLAGS = -Jmod -fPIC -ffree-line-length-512 -std=f95
#FFLAGS = -Jmod -fPIC -ffree-line-length-512 -g -fbacktrace -ffpe-trap='denormal'
#FFLAGS = -Jmod -fPIC -ffree-line-length-512 -g -fbacktrace -ffpe-trap='divide_by_zero'
#FFLAGS = -Jmod -fPIC -ffree-line-length-512 -g -fbacktrace -ffpe-trap='invalid_flag'
#FFLAGS = -c -fcheck=all
#FFLAGS =  -Ofast -march=native -mtune=native -g3 -fimplicit-none -Wall -Wextra --pedantic -Wunreachable-code -Wshadow -Wstack-protector
#F90    = ifort
#FFLAGS = -c -checkall
#MODPATH = ../../mymodules

LIBDIR     = lib
OBJDIR     = obj
MAINOBJDIR = obj
SOURCECOMMONDIR      = sources/common
SOURCETESTDIR        = sources/test
SOURCEMATTERDIR      = sources/matter
SOURCENUCDIR         = sources/nucleus
SOURCECRUSTDIR       = sources/crust
SOURCENEUTRONSTARDIR = sources/neutronStar
SOURCETOVDIR         = sources/tovSolver
MAINDIR    = main
BINDIR     = bin

OBJS = $(OBJDIR)/acc.o $(OBJDIR)/cst.o $(OBJDIR)/version.o $(OBJDIR)/commType.o $(OBJDIR)/spl.o $(OBJDIR)/matinv.o $(OBJDIR)/nle.o $(OBJDIR)/testType.o $(OBJDIR)/testIo.o $(OBJDIR)/matterFFGT0Type.o $(OBJDIR)/matterFFGT0Core.o $(OBJDIR)/matterFFGT0Io.o  $(OBJDIR)/matterBarT0AllType.o $(OBJDIR)/matterBarT0AllCoef.o $(OBJDIR)/matterBarT0AllDen.o $(OBJDIR)/matterBarT0FFGCore.o $(OBJDIR)/matterBarT0FFGIo.o $(OBJDIR)/matterBarT0MMCore.o $(OBJDIR)/matterBarT0MMIo.o $(OBJDIR)/matterBarT0QycCore.o $(OBJDIR)/matterBarT0QycIo.o $(OBJDIR)/matterBarT0PairFitCore.o $(OBJDIR)/matterBarT0PairIo.o $(OBJDIR)/matterBarT0AllCore.o $(OBJDIR)/matterBarT0AllIo.o $(OBJDIR)/matterLepT0Type.o $(OBJDIR)/matterLepT0Coef.o $(OBJDIR)/matterLepT0Den.o $(OBJDIR)/matterLepT0Core.o $(OBJDIR)/matterLepT0Io.o $(OBJDIR)/matterTotT0Type.o $(OBJDIR)/matterTotT0Coef.o $(OBJDIR)/matterTotT0Core.o $(OBJDIR)/matterTotT0Io.o $(OBJDIR)/matterBetaT0Type.o $(OBJDIR)/matterBetaT0Coef.o $(OBJDIR)/matterBetaT0Core.o $(OBJDIR)/matterBetaT0Io.o $(OBJDIR)/nucleusType.o $(OBJDIR)/nucleusAMECore.o $(OBJDIR)/nucleusAMEIo.o $(OBJDIR)/nucleusCLDMCoef.o $(OBJDIR)/nucleusCLDMCore.o $(OBJDIR)/nucleusCLDMIo.o $(OBJDIR)/nucleusCLDMFitCore.o $(OBJDIR)/nucleusCLDMFitIo.o $(OBJDIR)/neutronStarType.o $(OBJDIR)/neutronStarCore.o $(OBJDIR)/neutronStarIo.o $(OBJDIR)/crustType.o $(OBJDIR)/crustCore.o $(OBJDIR)/crustIo.o $(OBJDIR)/tovSolverType.o $(OBJDIR)/tovSolverEuler.o $(OBJDIR)/tovSolverCore.o $(OBJDIR)/tovSolverIo.o

MAINSRC = $(wildcard $(MAINDIR)/*.f95)
MAINOBJ = $(MAINSRC:$(MAINDIR)/%.f95=$(MAINOBJDIR)/%.o)
BIN = $(MAINSRC:$(MAINDIR)/%.f95=$(BINDIR)/%.e)

all: $(BIN) library

.PRECIOUS:$(OBJDIR)/%.o
.PRECIOUS:$(MAINOBJDIR)/%.o

library:
	$(F95) -shared -fPIC -o $(LIBDIR)/libnseos.so $(OBJS)

$(BINDIR)/%.e: $(OBJS) $(MAINOBJDIR)/%.o 
	$(F95) -o $@ $^

$(OBJDIR)/%.o: $(SOURCECOMMONDIR)/%.f95
	$(F95) $(FFLAGS) -c $< -o $@

$(OBJDIR)/%.o: $(SOURCETESTDIR)*/%.f95
	$(F95) $(FFLAGS) -c $< -o $@

$(OBJDIR)/%.o: $(SOURCEMATTERDIR)*/%.f95
	$(F95) $(FFLAGS) -c $< -o $@

$(OBJDIR)/%.o: $(SOURCENUCDIR)/%.f95
	$(F95) $(FFLAGS) -c $< -o $@

$(OBJDIR)/%.o: $(SOURCECRUSTDIR)/%.f95
	$(F95) $(FFLAGS) -c $< -o $@

$(OBJDIR)/%.o: $(SOURCENEUTRONSTARDIR)/%.f95
	$(F95) $(FFLAGS) -c $< -o $@

$(OBJDIR)/%.o: $(SOURCETOVDIR)/%.f95
	$(F95) $(FFLAGS) -c $< -o $@

$(MAINOBJDIR)/%.o: $(MAINDIR)/%.f95
	$(F95) $(FFLAGS) -c $< -o $@

configure:
	mkdir -p $(LIBDIR)
	mkdir -p $(OBJDIR)
	mkdir -p $(MAINOBJDIR)
	mkdir -p $(SOURCECOMMONDIR)
	mkdir -p $(SOURCETESTDIR)
	mkdir -p $(SOURCEMATTERDIR)Bar
	mkdir -p $(SOURCEMATTERDIR)Tot
	mkdir -p $(SOURCEMATTERDIR)Beta
	mkdir -p $(SOURCEMATTERDIR)FFG
	mkdir -p $(SOURCEMATTERDIR)Lep
	mkdir -p $(SOURCENUCDIR)
	mkdir -p $(SOURCENEUTRONSTARDIR)
	mkdir -p $(SOURCETOVDIR)
	mkdir -p $(MAINDIR)
	mkdir -p $(BINDIR)
	mkdir -p mod/

clean:
	rm -rf $(OBJDIR)/*;
	rm -rf $(MAINOBJDIR)/*;
	rm -rf mod/*;

cleanall:
	rm -rf $(LIBDIR);
	rm -rf $(OBJDIR);
	rm -rf $(MAINOBJDIR);
	rm -rf $(BINDIR);
	rm -rf mod;

#install_def:
#	echo "By default the library libnseos.so will be stored in lib/ folder "
#	echo "in the user home directory. Create this folder if non-existent."
#	echo "type yes to accept, or the path where you want to store it:"
#	echo "(yes or /path/where/to/store/libnseos.so"
#	mkdir -p ~/lib
#	cp lib/libnseos.so ~/lib/
#	rm -rf sources/

install:
#$(info The library libnseos.so will be stored in the folder:)
#$(info make install LIB=~/libtest)
#ifndef LIB
#override LIB=~/mylib
#endif
	LIB=$(HOME)/mylib
	echo $(LIB)
	mkdir -p $(LIB)
	cp lib/libnseos.so $(LIB)
#	rm -rf sources/

#test:
#	echo "hello"
#	echo $(LIB)

