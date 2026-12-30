// 1. GRID PARAMETERS
Im = 160; 
Jm = 400;

// 2. LOAD DATA
path_conc = "C:\Users\adivi\Concentration_equations\bin\ADP_Concentration.dat";
// Ensure the file exists before reading to avoid errors
if fileinfo(path_conc) <> [] then
    raw_data = fscanfMat(path_conc);
else
    error("Data file not found at: " + path_conc);
end

// 3. RESHAPE & EXTRACT WALL CONCENTRATION
// Mapping points to Im rows and Jm columns
Z_conc = matrix(raw_data, Im, Jm);

// Extract first column (Wall at y=0) and convert to mM
// Using transpose to ensure a row vector
wall_conc = Z_conc(:, 1)' * 1000; 

// 4. DEFINE COORDINATES
x_coords = linspace(0, 80, Im); 

// 5. HUBBLE DATA (Extracted from image)
h_axial = [40.0, 40.531, 40.628, 41.207, 42.075, 43.041, 44.344, 45.937, ..
           48.109, 48.736, 49.267, 50.377, 52.452, 54.962, 57.81, ..
           60.947, 64.615, 68.911, 72.338, 75.571, 79.191];

h_conc = [0.026, 0.077, 0.112, 0.167, 0.202, 0.232, 0.265, 0.295, ..
          0.319, 0.264, 0.226, 0.172, 0.127, 0.102, 0.086, 0.074, ..
          0.064, 0.057, 0.054, 0.049, 0.046];

// 6. PLOT
clf();

// Plotting Simulation Data
// 'bs-': blue, square markers, solid line
plot(x_coords, wall_conc, "bs-", "MarkerSize", 3, "Thickness", 1);

// Plotting Hubble Reference Data
// 'ro--': red, circle markers, dashed line
plot(h_axial, h_conc, "ro--", "MarkerSize", 4, "Thickness", 1.5);

// 7. FORMATTING
xtitle("ADP Validation: Simulation vs Hubble Paper", ..
       "X Position (um)", ..
       "Concentration (mM)");

// Set legend
legend(["Simulation (" + string(Im) + " Points)", "Hubble Paper"], "in_upper_right");

// Set axes limits and grid
ax = gca();
ax.data_bounds = [0, 0; 80, 0.4]; // [xmin, ymin; xmax, ymax]
xgrid(color("grey"));

printf("Success: Plotted simulation and Hubble data for comparison.\n");
