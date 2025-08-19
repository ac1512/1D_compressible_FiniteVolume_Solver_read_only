#include<iostream>
#include<algorithm>
#include<vector>
#include<fstream>
#include<cmath>
#include "utilities.hpp"
#include "FVM.hpp"
#include <iomanip>

using namespace std;

int main([[maybe_unused]] int argc, [[maybe_unused]] char *argv[]) 
{

   const char *mesh_file = "Files/geometry.txt";

   vector<double> nodes; //contains the nodes of the mesh
   vector<double> area; //contains the area at each node
   // read the mesh file
   readfile(mesh_file, nodes, area);

   //trivial print outs
   cout<<"Number of nodes in the mesh: " << nodes.size() << endl;
   cout<<"Number of data points for area: " << area.size() << endl;

   int NV = nodes.size(); //number of nodes
   int NE = NV-1; // number of elements
   int Nr_comp = 3; // number of components (area*density,area*momentum, area*energy)

   vector<FiniteVolume<double>> FVMs; // vector of FiniteVolume objects
   // reserve space for the FiniteVolume objects
   FVMs.reserve(NE);

   // Intial conditions
   // left state
   double rho_0l = 24.5;
   double u_0l = 0.0;
   double E_0l = 206954.0; 
   // right state
   double rho_0r =  1.225;
   double u_0r = 0.0;
   double E_0r = 206954.0;
   //Final time
   double Final_time  = 0.1; //user defined final time
   double snapshot_time = 0.1; // time at which the solution is saved


   // calling the FiniteVolume constructor
   for (int i = 0; i < NE; ++i)
   {

      double dx = nodes[i+1] - nodes[i]; // width of the control volume
      FVMs.emplace_back(nodes[i], nodes[i+1], dx, area[i], area[i+1], Nr_comp);

      double mp = (nodes[i] + nodes[i+1]) / 2.0; // midpoint
      double Am = (area[i] + area[i+1]) / 2.0; // area at the midpoint

      vector<double> initial_condition(Nr_comp, 0.0);
      if(mp < 0)
      {
         initial_condition[0] = Am * rho_0l; // area*density
         initial_condition[1] = Am * rho_0l * u_0l; // area*momentum
         initial_condition[2] = Am * rho_0l * E_0l; // area*density*energy
      }
      else
      {
         initial_condition[0] = Am * rho_0r; // area*density
         initial_condition[1] = Am * rho_0r * u_0r; // area*momentum
         initial_condition[2] = Am * rho_0r * E_0r; // area*density*energy
      }
      // setting the initial conditions.       
      FVMs[i].Set_initial_condition(initial_condition);

      // setting up the boundary flags
      if(i==0)
      {
         FVMs[i].set_bdr_flag(0); // left boundary condition
      }
      else if(i == NE-1)
      {
         FVMs[i].set_bdr_flag(2); // right boundary condition
      }
      else
      {
         FVMs[i].set_bdr_flag(1); // interior boundary condition
      } 
   }

   double dt = 5.0E-6; // time step size (computed using CFL condition)
   int num_steps = round(Final_time/dt); // number of time steps
   double time = 0.0;   // tracks the simulation time

   int snapshot_index = round(snapshot_time/dt)-1; // index at which the solution will be saved 

   //loop over time  using explicit Euler time integeration
   for(int i  = 0; i < num_steps; ++i)
   {
      //loop over element
      for(int j = 0; j < NE; ++j)
      {
         vector<double> solution_prev_left(Nr_comp, 0.0);
         vector<double> solution_prev_right(Nr_comp, 0.0);

         if(j == 0) // left boundary
         {
            FVMs[j].get_solution_prev(solution_prev_left);
            FVMs[j+1].get_solution_prev(solution_prev_right);
            double Aml = FVMs[j].get_area(); // area at the left boundary
            double Amr = FVMs[j+1].get_area(); // area at the right boundary
            FVMs[j].update_solution_euler(dt,Aml,Amr,solution_prev_left, solution_prev_right);
         }
         else if(j == NE-1) //right boundary
         {
            FVMs[j-1].get_solution_prev(solution_prev_left);
            FVMs[j].get_solution_prev(solution_prev_right);
            double Aml = FVMs[j-1].get_area(); // area at the left boundary
            double Amr = FVMs[j].get_area(); // area at the right boundary
            FVMs[j].update_solution_euler(dt,Aml,Amr,solution_prev_left, solution_prev_right);
         }
         else // interior elements
         {
            FVMs[j-1].get_solution_prev(solution_prev_left);
            FVMs[j+1].get_solution_prev(solution_prev_right);
            double Aml = FVMs[j-1].get_area(); // area at the left boundary
            double Amr = FVMs[j+1].get_area(); // area at the right boundary
            FVMs[j].update_solution_euler(dt,Aml,Amr,solution_prev_left, solution_prev_right);
         }
      }
      // swap the solution vectors for the next time step
      for(int j = 0; j < NE; ++j)
      {
         FVMs[j].swap_timesteps();
      }
      time += dt; // update the time

      // output the solution at the specified snapshot time
      if(i == snapshot_index) // currently part of the for loop but needs to be put in a function
      {
         ofstream output_file("solution.txt");
         cout<<" Time step: " << i <<"  "<<time<<endl;
         for(int j = 0; j < NE; ++j)
         {
            vector<double> sol_prev(Nr_comp, 0.0);
            FVMs[j].get_solution_prev(sol_prev); // get the solution at current time step (swapping has already taken place)
            double area_j = FVMs[j].get_area(); // area at the midpoint
            double xm = FVMs[j].get_xm(); // midpoint
            double pres = (0.4 * (sol_prev[2] - 0.5 * sol_prev[1] * sol_prev[1] / sol_prev[0]))/area_j; // 

            output_file<<setprecision(16) << xm << " " 
                        << sol_prev[0]/area_j<< " " // density
                        << sol_prev[1]<< " " // velocity
                        << sol_prev[2]<< " " // energy
                        <<pres<<" " // pressure
                        <<area_j // area
                        << endl;
         }
         output_file.close();
      }
   }
   return 0;
}