void Read_pointer_bin(const string filename, double *v, const int n){
	
    // Open a binary file for reading.
    std::ifstream infile(filename, std::ios::in | std::ios::binary);

    if (!infile) {
        std::cerr << "Failed to open the file for reading." << std::endl;
        return;
    }

    // Read the file into the array.
    infile.read(reinterpret_cast<char*>(v), sizeof(double) * n);

    // Close the file.
    infile.close();

}

void Read_doublepointer_bin(const string filename, int **v, const int n1, const int n2){

    int it;
	
    // Open a binary file for reading.
    std::ifstream infile(filename, std::ios::in | std::ios::binary);

    if (!infile) {
        std::cerr << "Failed to open the file for reading." << std::endl;
        return;
    }

    // Read the file into the array.
    for(it=0;it<n1;it++)
    	infile.read(reinterpret_cast<char*>(v[it]), sizeof(int) * n2);

    // Close the file.
    infile.close();

}

void Save_doublepointer_bin(const string filename, int **v, const int n1, const int n2){

	int it;
	
    // Open a binary file for writing.
    std::ofstream outfile(filename, std::ios::out | std::ios::binary);

    if (!outfile) {
        std::cerr << "Failed to open the file for writing." << std::endl;
        return;
    }

    // Read the file into the array.
    for(it=0;it<n1;it++)
    	outfile.write(reinterpret_cast<const char*>(v[it]), sizeof(int) * n2);

    // Close the file.
    outfile.close();

}

void Save_binary_double(const string filename, const double array[], const int size){
    // Open a binary file for writing.
    std::ofstream outfile(filename, std::ios::out | std::ios::binary);

    if (!outfile) {
        std::cerr << "Failed to open the file for writing." << std::endl;
        return;
    }

    // Write the array to the binary file.
    outfile.write(reinterpret_cast<const char*>(array), sizeof(double) * size);

    // Close the file.
    outfile.close();
}

void Save_params(const string name, const int seed, const int iep, const bool append){
  ofstream out;
  if(append)
      out.open(name.c_str(),ios::out|ios::app);
  else{
      out.open(name.c_str(),ios::out);
      out << "# Random seed, Rate, Lambda, Diff, Wind, Epsilon, agents' parameters and then source position" << endl;
      out << seed << endl;
      out << source.para.Rate << "  " << source.para.Lambda << "  " << source.para.Diff << "  " << source.para.Wind << "  " << source.para.eps << endl;
      out << agent[0].para.Rate << "  " << agent[0].para.Lambda << "  " << agent[0].para.Diff << "  " << agent[0].para.Wind << "  " << agent[0].para.eps << endl;
  }
  
  if(out.is_open()){
      out << iep << "  " << floor(source.x) << "  " << floor(source.y) << endl;
      for(int iag=0;iag<Nagents;iag++)
          out << iep << "  " << iag << "  " << agent[iag].rA.x << "  " << agent[iag].rA.y << "  " << agent[iag].weight << "  " << manhattan(agent[iag].rA.x,agent[iag].rA.y,floor(source.x),floor(source.y)) << endl;
      out.close();
  }
  else{
      cout << "ERROR: Unable to open the file: " << name << endl;
  }
}


void Save_vector(const string name, const vect vect_variable, const int col, const bool append)
{
  ofstream out;
  
  if(append)
    out.open(name.c_str(),ios::out|ios::app);
  else
    out.open(name.c_str(),ios::out);

  if(out.is_open()){
    int Npoints = vect_variable.size()/col;
    
    for(int i=0;i<Npoints;i++){
        for(int j=0;j<col;j++)
          out << vect_variable[col*i+j] << "   ";
        out << endl;
    }
    out.close();
  }
  else{
    cout << "ERROR: Unable to open the file: " << name << endl;
  }
}

void Save_vectorint(const string name, const vectint vect_variable, const int col)
{
  ofstream out;
  out.open(name.c_str(),ios::out);

  if(out.is_open()){
    int Npoints = vect_variable.size()/col;
    
    for(int i=0;i<Npoints;i++){
        for(int j=0;j<col;j++)
          out << vect_variable[col*i+j] << "   ";
        out << endl;
    }
    out.close();
  }
  else{
    cout << "ERROR: Unable to open the file: " << name << endl;
  }
}

void Save_vector_bin(const string name, const vect v, const int col, const bool append)
{
    // Determine the file open mode based on the specified WriteMode
    std::ios_base::openmode open_mode = std::ios::binary | std::ios::out;
    
    if(append)
        open_mode |= std::ios::app;

    // Open the file with the specified mode
    std::fstream out(name, open_mode);
	//fstream out (name, ios::binary|ios::out);
	out.write((char*)&v[0], v.size()*sizeof(double));
	out.close();

}

void Save_vectorint_bin(const string name, const vectint v, const int col, const bool append)
{
    // Determine the file open mode based on the specified WriteMode
    std::ios_base::openmode open_mode = std::ios::binary | std::ios::out;
    
    if(append)
        open_mode |= std::ios::app;

    // Open the file with the specified mode
    std::fstream out(name, open_mode);
	//fstream out (name, ios::binary|ios::out);
	out.write((char*)&v[0], v.size()*sizeof(int));
	out.close();
}
