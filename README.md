Finite Volume Code: The code computes a cell-centered first-order
finite volume approximation of the gas-dynamical equations. The main driving
class, called FiniteVolume, in the attached code is templated as follows:
template<typename T, template<typename> class Container = std : : vector > class FiniteVolume
{
// . . . code here
} ;
The template parameter T allows the user to run the code with different datatypes for performing the arithmetic by modifying main.cpp. The template parameter Container enables the user or developer to use custom containers for data handling in the future. The default container is the std::vector class from the STL library. When using custom containers, the user or developer must ensure that their container’s member functions are compatible with those of the default container. The following features were planned but were not implemented in the current iteration of the code:

1. Reading the initial conditions, time step size, and other program parameters from an external file.
2. Implicit Euler or explicit RK4 time integration.
3. Another choice of numerical flux, such as Roe flux with entropy fix.
4. Distributed memory parallelism using MPI.

##How to Compile the Code: 
The code is supplied with a makefile, which compiles the code using the C++17 standard. The code uses standard C++ libraries. To compile the code, execute:
1. make clean; make
This compiles the code, producing object files in the obj subdirectory and the executable, named program, in the main directory. The code also outputs the solution at a
user-specified time to a file named solution.txt. The .cpp files are located in the src/directory, and the .hpp files are located in the include/ directory. The geometry file used as an input for this code could be found in Files subdirectory.
