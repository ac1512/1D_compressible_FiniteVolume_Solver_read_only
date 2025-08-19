#include<iostream>
#include<algorithm>
#include<vector>
#include <cstdio>
#include<fstream>
#include "utilities.hpp"
#include <iomanip>
using namespace std;


void readfile(const string& filename, vector<double> & nodes,vector<double>& data)
{
   FILE *file = fopen(filename.c_str(), "r");
   if (!file) {
      cerr << "Error opening file: " << filename << endl;
      return;
   }

   double val1,val2;

   while (fscanf(file, "%lf %lf", &val1, &val2) == 2) {
      nodes.push_back(val1);
      data.push_back(val2);
   }

   fclose(file);
}

