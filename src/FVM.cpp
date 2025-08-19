#include<iostream>
#include<algorithm>
#include<vector>
#include<fstream>
#include <cmath>
#include "FVM.hpp"

using namespace std;

// definition of the constructor
template<typename T, template<typename> class Container>
FiniteVolume<T,Container>::FiniteVolume(T &xl, T &xr, T &dx, T &Al, T &Ar, int &nr_comp)
    : xl(xl), xr(xr), nr_comp(nr_comp), dx(dx),Al(Al),Ar(Ar)
{
   xm = (xl + xr) /(static_cast<T>(2.0)); // midpoint
   solution_prev.resize(nr_comp, static_cast<T>(0.0)); // Memory allocation and initialization
   solution_current.resize(nr_comp, static_cast<T>(0.0)); // Memory allocation and initialization
   da_dx = (Ar - Al) / dx; // compute the area gradient
   area = (Al+Ar)/(static_cast<T>(2.0)); // compute the area at the midpoint
};

// computes the flux for the given a state vector
// solution: container holding the sate vector
// flux_vec: container to hold the computed flux vector
template<typename T, template<typename> class Container>
void FiniteVolume<T,Container>::ComputeFlux(Container<T> &solution,Container<T> &flux_vec)
{
   //check if the size of the flux vector is equal to the number of components
   if (int(flux_vec.size()) != nr_comp) {
      cerr << "Error: Flux vector size does not match number of components." << endl;
      return;
   }
   // compute the flux for each component
   flux_vec.assign(nr_comp, static_cast<T>(0.0)); // initialize flux vector to zero
   T Ap = static_cast<T>(0.4)*(solution[2]-(solution[1]*solution[1]/(static_cast<T>(2.0)*solution[0]))); 
   flux_vec[0] = solution[1];
   flux_vec[1] = solution[1]*solution[1]/solution[0] + Ap;
   flux_vec[2] = solution[1]*solution[2]/solution[0] + Ap*solution[1]/solution[0];

}

// computes the source term for the given a state vector
// Aml: area at the left boundary
// Amr: area at the right boundary
// solution: container holding the state vector
// source_vec: container to hold the computed source vector
// Source terms is treated as volume term
template<typename T, template<typename> class Container>
void FiniteVolume<T,Container>:: ComputeSource(T &Aml, T &Amr,Container<T>&solution, Container<T> &source_vec)
{
   //check if the size of the source vector is equal to the number of components
   if (int(source_vec.size()) != nr_comp) {
      cerr << "Error: Source vector size does not match number of components." << endl;
      return;
   }
   // compute the source for each component
   source_vec.assign(nr_comp,static_cast<T>(0.0)); // initialize source vector to zero
   T pres = static_cast<T>(0.0);
   // pressure at this finite volume using the solution at previous time step
   pres = ComputePressure(solution);
   source_vec[1] = pres*(Amr-Aml)/2.0;

};

// computes the pressure for the given a state vector
// solution: container holding the state vector
// returns the pressure computed using the equation of state
template<typename T, template<typename> class Container>
T FiniteVolume<T,Container>::ComputePressure(Container<T> &solution)
{
   T rho,u,E;
   rho = solution[0]/area; // density
   u = solution[1]/solution[0]; // velocity
   E = solution[2]/solution[0]; // total energy
   T pres = static_cast<T>(0.4)*rho*(E - static_cast<T>(0.5)*u*u); // pressure using the ideal gas law
   return pres;
};

// computes the maximum wave speed using the left and right states
// solution_left: container holding the left state vector
// solution_right: container holding the right state vector
// Aml: area at the left boundary
// Amr: area at the right boundary
// returns the maximum wave speed computed using the left and right states
template<typename T, template<typename> class Container>
T FiniteVolume<T,Container>::ComputeMaxWaveSpeed(Container<T> &solution_left, Container<T> &solution_right, T &Aml, T &Amr)
   {
   // Compute the maximum wave speed
   T rho_l, u_l, E_l, rho_r, u_r, E_r;
   //
   // left hand primitive variables
   rho_l = solution_left[0]/Aml; // density
   u_l = solution_left[1]/solution_left[0]; // velocity
   E_l = solution_left[2]/solution_left[0]; // total energy
   // right hand primitive variables
   rho_r = solution_right[0]/Amr; // density
   u_r = solution_right[1]/solution_right[0]; // velocity
   E_r = solution_right[2]/solution_right[0]; // total energy

   T v_mag_l = abs(u_l); //magnitude of the left cell velo
   T v_mag_r = abs(u_r); //magnitude of the right cell velocity

   T p_l = static_cast<T>(0.4)*(E_l - static_cast<T>(0.5)*u_l*u_l); // pressure in the left cell
   T p_r = static_cast<T>(0.4)*(E_r - static_cast<T>(0.5)*u_r*u_r); // pressure in the right cell

   T c_l = sqrt(static_cast<T>(1.4)*p_l/rho_l); // speed of sound in the left cell
   T c_r = sqrt(static_cast<T>(1.4)*p_r/rho_r); // speed of sound in the right cell

   T max_wave_speed = max(v_mag_l,v_mag_r) + max(c_l,c_r); // maximum wave speed
   return max_wave_speed;
   }

// computes the numerical fluxes using the Lax-Friedrichs method
// Aml: area at the left boundary
// Amr: area at the right boundary
// solution_left: container holding the left state vector
// solution_center: container holding the center state vector
// solution_right: container holding the right state vector
// Num_flux_vec_left: container to hold the numerical flux vector at the left boundary
// Num_flux_vec_right: container to hold the numerical flux vector at the right boundary
template<typename T, template<typename> class Container>
void FiniteVolume<T,Container>::Compute_Num_Flux(T &Aml,T &Amr,
                                                Container<T> &solution_left, 
                                                Container<T> &solution_center,
                                                Container<T> &solution_right,
                                                Container<T> &Num_flux_vec_left,
                                                Container<T> &Num_flux_vec_right)
{

   Container<T> flux_left(nr_comp, static_cast<T>(0.0));
   Container<T> flux_right(nr_comp, static_cast<T>(0.0));
   Container<T> flux_center(nr_comp, static_cast<T>(0.0));
   // modifying the solution_left or solution_right to
   // include the boundary conditions
   if(bdr_flag == 0)
   {
      solution_left[1] = static_cast<T>(0.0); // zero velocity at the left boundary
   }
   if(bdr_flag == 2)
   {
      solution_right[1] = static_cast<T>(0.0); // zero velocity at the right boundary
   }
   // Lax Friedrichs numerical flux computation
   T max_wave_speed = ComputeMaxWaveSpeed(solution_left, solution_right, Aml, Amr);
   // Compute the flux for the left, right and center states
   ComputeFlux(solution_left,  flux_left);
   ComputeFlux(solution_right, flux_right);
   ComputeFlux(solution_center,  flux_center);
   // Compute the numerical fluxes
   for(int i = 0; i <nr_comp; ++i)
   {
      Num_flux_vec_left[i] = static_cast<T>(0.5)*(flux_left[i] + flux_center[i])
       - static_cast<T>(0.5)*max_wave_speed*((solution_center[i]/area) - (solution_left[i]/Aml))*((Aml + area)/(static_cast<T>(2.0)));  
      
      Num_flux_vec_right[i] = static_cast<T>(0.5)*(flux_right[i] + flux_center[i])
       - static_cast<T>(0.5)*max_wave_speed*((solution_right[i]/Amr) - (solution_center[i]/area))*((area + Amr)/(static_cast<T>(2.0)));
   }
}

// sets the initial condition for the solution at previous time step
// initial_condition: container holding the initial condition vector
template<typename T, template<typename> class Container>
void FiniteVolume<T,Container>::Set_initial_condition(Container<T> &initial_condition)
{
   // check if the size of the initial condition vector is equal to the number of components
   if (int(initial_condition.size()) != nr_comp) {
      cerr << "Error: Initial condition vector size does not match number of components." << endl;
      return;
   }
   // set the initial condition for the solution at previous time step
   for(int i = 0; i < nr_comp; ++i)
   {
      solution_prev[i] = initial_condition[i];
   }
};

// updates the solution using explicit Euler time integration
// dt: time step size
// Aml: area at the left boundary
// Amr: area at the right boundary
// solution_prev_left: container holding the left state vector at previous time step
// solution_prev_right: container holding the right state vector at previous time step
template<typename T, template<typename> class Container>
void FiniteVolume<T,Container>::update_solution_euler(T &dt, T &Aml, T &Amr,
                                                 Container<T> solution_prev_left,
                                                 Container<T> solution_prev_right)
{
   // check if the size of the solution vectors is equal to the number of components
   if (int(solution_prev_left.size()) != nr_comp || int(solution_prev_right.size()) != nr_comp) {
      cerr << "Error: Solution vector size does not match number of components." << endl;
      return;
   }

   Container<T> Num_flux_vec_left(nr_comp, static_cast<T>(0.0));
   Container<T> Num_flux_vec_right(nr_comp, static_cast<T>(0.0));
   Container<T> source_vec(nr_comp, static_cast<T>(0.0));
   // Compute the numerical fluxes
   Compute_Num_Flux(Aml, Amr, solution_prev_left, solution_prev, solution_prev_right, Num_flux_vec_left, Num_flux_vec_right);
   // Compute the source terms
   ComputeSource(Aml,Amr,solution_prev,source_vec);
   // Update the solution at the current time step
   for(int i = 0; i < nr_comp; ++i)
   {
      solution_current[i] = solution_prev[i]
                           - (dt/dx)*(Num_flux_vec_right[i] - Num_flux_vec_left[i])
                           + (dt/dx)*source_vec[i];
   }


}
// Explicit template instantiations (for diffferent types and containers)
template class FiniteVolume<double, vector>;
template class FiniteVolume<float,  vector>;