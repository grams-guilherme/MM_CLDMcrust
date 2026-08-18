
# nseosfor

Original codes for Neutron Star EoS (in fortran95). A compilation of
the sources using make is necessary to produce the share object which
is read by the python wrapper.

## Compilation of the fortran sources:

In the folder nseosfor/, then launch the following orders:

$ make cleanall

$ make configure

$ make

$ make clean

## make the library visible from python

You have to tell the python code where is located the libnseos.so shared object. This is done by defining the variable name NSEOS_SO_FILE with the absolute path to libnseos.so

You can for instance copy the following line to your .profile script:

export NSEOS_SO_PATH=/home/nseosfor-v0.1/lib/libnseos.so

To know the absolute path, go to the folder lib and launch pwd.

## test the compilation of the library before going to python toolkit

(Here we could add some direct test of the library to check everything is fine - not yet done).

## Finaly

Now everything is ready for nseospy.




