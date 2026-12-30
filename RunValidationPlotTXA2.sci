// (160 x 200)
Im = 160; 
Jm = 200; 

// LOAD DATA
path_conc = "C:\Users\adivi\TXA2_transport\bin\TXA2_Concentration.dat";

if fileinfo(path_conc) <> [] then
    raw_data = fscanfMat(path_conc);
else
    error("Data file not found at: " + path_conc);
end

Z_conc = matrix(raw_data, Im, Jm);

wall_conc1 = Z_conc(:, 1)' * 1e6;
wall_conc2 = Z_conc(:, 3)' * 1e6;
wall_conc3 = Z_conc(:, 5)' * 1e6; 
wall_conc4 = Z_conc(:, 7)' * 1e6; 
wall_conc5 = Z_conc(:, 9)' * 1e6;  

//(X remains 80um long)
x_coords = linspace(0, 80, Im); 

clf();
// Simulation Data 
plot(x_coords, wall_conc1, "b-", "MarkerSize", 3, "Thickness", 1);
plot(x_coords, wall_conc2, "r-", "MarkerSize", 3, "Thickness", 1);
plot(x_coords, wall_conc3, "y-", "MarkerSize", 3, "Thickness", 1);
plot(x_coords, wall_conc4, "m-", "MarkerSize", 3, "Thickness", 1);
plot(x_coords, wall_conc5, "c-", "MarkerSize", 3, "Thickness", 1);



//FORMATTING
xtitle("ADP Validation (160x200): Simulation", ..
       "X Position (um)", ..
       "Concentration (mM)");

ax = gca();
ax.data_bounds = [0, 0; 80, 30]; 

xgrid(color("grey"));
printf("Success: Plotted 160x200 simulation data.\n");

//Data
axial_position = [40.0, 41.0, 42.0, 43.0, 44.0, 45.0, 46.0, 47.0, 48.0, 49.0, 50.0, 51.0, 52.0, 53.0, 54.0, 55.0, 56.0, 57.0, 58.0, 59.0, 60.0, 61.0, 62.0, 63.0, 64.0, 65.0, 66.0, 67.0, 68.0, 69.0, 70.0, 71.0, 72.0, 73.0, 74.0, 75.0, 76.0, 77.0, 78.0, 79.0, 80.0];

conc_0 = [0.2, 4.8, 8.5, 11.0, 12.8, 14.1, 15.2, 16.1, 16.8, 17.3, 16.2, 11.5, 8.8, 7.7, 7.1, 6.6, 6.2, 5.9, 5.6, 5.3, 5.1, 4.9, 4.7, 4.5, 4.35, 4.2, 4.05, 3.9, 3.75, 3.6, 3.45, 3.35, 3.25, 3.15, 3.05, 2.95, 2.85, 2.75, 2.65, 2.55, 2.45];

conc_1 = [0.0, 0.1, 0.5, 1.2, 2.1, 3.1, 4.2, 5.3, 6.4, 7.5, 8.3, 8.1, 7.7, 7.3, 6.8, 6.4, 6.0, 5.7, 5.4, 5.1, 4.9, 4.7, 4.5, 4.3, 4.15, 4.0, 3.85, 3.7, 3.55, 3.4, 3.25, 3.15, 3.05, 2.95, 2.85, 2.75, 2.65, 2.55, 2.45, 2.35, 2.25];

conc_2 = [0.0, 0.0, 0.0, 0.1, 0.3, 0.6, 1.0, 1.4, 1.8, 2.2, 2.6, 3.0, 3.4, 3.8, 4.1, 4.4, 4.6, 4.7, 4.8, 4.75, 4.65, 4.5, 4.35, 4.2, 4.05, 3.9, 3.75, 3.6, 3.45, 3.3, 3.15, 3.05, 2.95, 2.85, 2.75, 2.65, 2.55, 2.45, 2.35, 2.25, 2.15];

conc_3 = [0.0, 0.0, 0.0, 0.0, 0.0, 0.05, 0.15, 0.25, 0.35, 0.45, 0.6, 0.75, 0.9, 1.05, 1.2, 1.35, 1.5, 1.65, 1.75, 1.85, 1.95, 2.05, 2.15, 2.2, 2.25, 2.22, 2.18, 2.12, 2.05, 1.98, 1.9, 1.82, 1.75, 1.68, 1.61, 1.54, 1.47, 1.4, 1.34, 1.28, 1.22];

conc_4 = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.05, 1.1, 1.15, 1.18, 1.2, 1.22, 1.23, 1.24, 1.25, 1.22, 1.19, 1.16, 1.12, 1.08];

conc_5 = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.05, 0.05, 0.08, 0.1, 0.12, 0.15, 0.18, 0.2, 0.22, 0.25, 0.28, 0.3, 0.32, 0.34, 0.36, 0.38, 0.4, 0.42, 0.44, 0.46, 0.48, 0.5, 0.51, 0.52, 0.53, 0.54, 0.55, 0.56, 0.57, 0.58, 0.59];

// Plotting
plot(axial_position, conc_0, "r-o"); // Red with circles
plot(axial_position, conc_1, "g-s"); // Green with squares
plot(axial_position, conc_2, "b-d"); // Blue with diamonds
plot(axial_position, conc_3, "m-^"); // Magenta with triangles
plot(axial_position, conc_4, "c-v"); // Cyan with inverted triangles


// Add Titles and Labels
xtitle("Concentration Profiles vs Axial Position", "Axial Position", "Concentration");

// Add Legend
legend(["sim 0 um ", "sim 1 um", "sim 2 um", "sim 3 um","sim 4 um","Ref 0um", "Ref 1 um", "Ref 2 um", "Ref 3 um", "Ref 4 um"], pos=1);

// Turn on Grid
xgrid();

