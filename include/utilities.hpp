#include <string>
#include <vector>
// #include "FVM.hpp"

using namespace std;

// purpose: reads the geometry file and fills the nodes and data vectors
// filename: name of the file to read
// nodes: vector to store the nodes
// data: vector to store the data (area in this case)
void readfile(const string& filename, vector<double> & nodes,vector<double>& data);