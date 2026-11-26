/* ------------ Routines to manipulate dns full time series ---------------- */

string select_dns_data(const int iep, const int times){

    string dns_file;
    
    if(iep<times)  
      dns_file = "../../Olfactory_search/dns_data/time_series/time_series_data_source1_wind3_x_extent_1536_y_extent_1536_z_extent_15_nx_128_ny_128_nz_1.bin";
    else if(iep<2*times)
      dns_file = "../../Olfactory_search/dns_data/time_series/time_series_data_source2_wind3_x_extent_1536_y_extent_1536_z_extent_15_nx_128_ny_128_nz_1.bin";
    else if(iep<3*times)
      dns_file = "../../Olfactory_search/dns_data/time_series/time_series_data_source3_wind3_x_extent_1536_y_extent_1536_z_extent_15_nx_128_ny_128_nz_1.bin";
    else if(iep<4*times)
      dns_file = "../../Olfactory_search/dns_data/time_series/time_series_data_source4_wind3_x_extent_1536_y_extent_1536_z_extent_15_nx_128_ny_128_nz_1.bin";
    else if(iep<5*times)
      dns_file = "../../Olfactory_search/dns_data/time_series/time_series_data_source5_wind3_x_extent_1536_y_extent_1536_z_extent_15_nx_128_ny_128_nz_1.bin";

    return dns_file;
}

//Import one snapshot of the time series only
void import_dns_snapshot(const string& dns_file, const int t){

  // Calculate the offset based on the size of each matrix and the timestep
  streampos offset = static_cast<streampos>(t) * sizeof(double) * NX * NY;

  // Read data from the binary file
  ifstream input_file(dns_file, std::ios::binary);
  
  if(!input_file.is_open())
    cerr << "Error opening input file: " << dns_file << endl;

  // Move the file pointer to the desired position
  input_file.seekg(offset, std::ios::beg);
  
  //for(int ix=0;ix<NX;ix++)
  	//input_file.read(reinterpret_cast<char*>(dnsHits_snapshot[ix]), sizeof(int) * NY);
  
  // Read the chunk of data directly into the pre-allocated array  
  input_file.read(reinterpret_cast<char*>(dnsHits_snapshot), sizeof(double) * NX * NY);

  if(!input_file)
    cerr << "Error reading from input file: " << dns_file << endl;
    
  // Close the file
  input_file.close();
}

//Import one snapshot of the time series only
void export_dns_snapshot(const string& dns_file){

  ofstream output_file(dns_file, std::ios::out | std::ios::binary);
  
  if(!output_file.is_open())
      cerr << "Error opening output file: " << dns_file << endl;
  
  output_file.write(reinterpret_cast<char*>(dnsHits_snapshot), sizeof(double) * NX * NY);    

  if(!output_file)
      cerr << "Error writing on output file: " << dns_file << endl;
    
  // Close the file
  output_file.close();
}

//Shift snapshot of the time series to adjust to the actual source position
int shift_dns_snapshot() {

    //Shift data depending on where we put the source
    int shiftX = given_rS.x-(NX-1);
    int shiftY = given_rS.y-NY/2; 
    int min_hits = 0;

    //Initialize the temporary array to zeros
    for (int i = 0; i < NX; i++) {
        for (int j = 0; j < NY; j++) {
            temp2D[i][j] = 0.;
        }
    }

    // Apply the shift operation to the temporary array
    for (int x = 0; x < NX; x++) {
        for (int y = 0; y < NY; y++) {
            int newX = x + shiftX;
            int newY = y + shiftY;

            // Check if the new coordinates are within bounds
            if (newX >= 0 && newX < NX && newY >= 0 && newY < NY) {
                temp2D[newX][newY] = dnsHits_snapshot[x][y];
            }
         }   
    }   
    
    for (int x = 0; x < NX; x++) {
        for (int y = 0; y < NY; y++) {
            dnsHits_snapshot[x][y] = temp2D[x][y];
            min_hits = max(min_hits,(int) dnsHits_snapshot[x][y]);
        }
    }
    
    return min_hits;
}

// Function to print a randomly selected entry exceeding the threshold
vec2d place_from_hits(){
    vectint exceedingX,exceedingY;
    vec2d position;
    int size_exceed,randomIndex;
    
    for (int x = 5; x < NX-5; x++) {
        for (int y = 5; y < NY-5; y++) {
            if (dnsHits_snapshot[x][y] > c_thr-DBL_EPSILON) {
                exceedingX.push_back(x);
                exceedingY.push_back(y);
            }
        }
    }
    
    size_exceed = exceedingX.size();
    randomIndex = (int) (drand48()*size_exceed);
    randomIndex = min(randomIndex, size_exceed-1);
    
    position.x = exceedingX[randomIndex];
    position.y = exceedingY[randomIndex];

    exceedingX.clear();
    exceedingY.clear();
    
    return position;
}

/* ------------------------------------------------------------------------- */