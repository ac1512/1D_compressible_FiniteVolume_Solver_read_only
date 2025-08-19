#include<iostream>
#include<algorithm>
#include<vector>
#include<fstream>
using namespace std;

// default continer is vector, but can be changed to other containers like array, deque, etc.
// or even user defined containers
template<typename T, template<typename> class Container = vector>
class FiniteVolume
{
   protected:

   // xl: left boudnary
   // xr: right boundary
   // xm: middle point between xl and xr
   T xl,xr,xm;
   //nr_comp: number of components
   int nr_comp;
   // width: width of the control volume
   T dx;
   // area at the midpoint
   T area;
   // Al: area at the left boundary
   // Ar: area at the right boundary
   // da_dx: change in area with respect to x (computed using finite difference)
   T Al,Ar,da_dx;
   
   // bdr_flag: boundary flag to indicate whether the element is at the left boundary, right boundary or interior
   // 0: left boundary, 1: interior, 2: right boundary
   int bdr_flag;

   Container<T> solution_prev; // solution at previous step   
   Container<T> solution_current; // solution at current step

   public:
   FiniteVolume(T &xl, T &xr, T &dx, T &Al, T &Ar, int &nr_comp); //constructor

   virtual void ComputeFlux(Container<T> &solution,Container<T> &flux_vec); //computes the flux for the given a state vector

   virtual void ComputeSource(T &Aml, T &Amr,Container<T>&solution, Container<T> &source_vec); // computes the source term for the given a state vector

   virtual T ComputePressure(Container<T> &solution); // computes the pressure for the given a state vector

   // computes the maximum wave speed using the left and right states
   virtual T ComputeMaxWaveSpeed(Container<T> &solution_left, Container<T> &solution_right, T &Aml, T &Amr);

   // computes the numerical fluxes using the Lax-Friedrichs method
   virtual void Compute_Num_Flux(T &Aml,T &Amr, Container<T> &solution_left,
                        Container<T> &solution_center, 
                        Container<T> &solution_right,
                        Container<T> &Num_flux_vec_left,
                        Container<T> &Num_flux_vec_right);

   // sets the initial condition for the solution at previous time step
   virtual void Set_initial_condition(Container<T> &initial_condition);
   // sets the boundary flag
   virtual void set_bdr_flag(int flag) { bdr_flag = flag; } 

   // updates the solution using explicit Euler time integration
   virtual void update_solution_euler(T &dt,T &Aml, T &Amr,
                        Container<T> solution_prev_left,
                        Container<T> solution_prev_right);


   // Getters and setters for the protected members
   // copies the solution at previous time step to the provided container
   virtual void get_solution_prev(Container<T> &sol_prev) const {
      sol_prev[0] = solution_prev[0];
      sol_prev[1] = solution_prev[1];
      sol_prev[2] = solution_prev[2];
   }
   // sets the solution at previous time step from the provided container
   virtual void set_solution_prev(const Container<T> &sol_prev) {
      solution_prev[0] = sol_prev[0];
      solution_prev[1] = sol_prev[1];
      solution_prev[2] = sol_prev[2];
   }
   // obtains the area at the midpoint 
   T get_area() const {
      return area;
   }
   // obtains the midpoint
   T get_xm() const {
      return xm;
   }
   // swaps the solution vectors for the next time step
   virtual void swap_timesteps() {
      solution_prev[0] = solution_current[0];
      solution_prev[1] = solution_current[1];
      solution_prev[2] = solution_current[2];
   }   

};