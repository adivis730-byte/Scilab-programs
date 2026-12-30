// GRID & DOMAIN PARAMETERS
Im = 160; 
Jm = 200; 
x_length = 80;  // Length of your simulation domain
y_width = 100;  // Total width (height) of the domain

// Simulation
path_conc = "C:\Users\adivi\ADP_transport\bin\ADP_Concentration.dat";
if fileinfo(path_conc) <> [] then
    raw_data = fscanfMat(path_conc);
    Z_conc = matrix(raw_data, Im, Jm);
else
    error("Simulation data file not found.");
end

x_sim = linspace(0, x_length, Im); 
dy = y_width / (Jm - 1);

//  remains anchored to 40)
h_axial = [35.0, 38.5, 39.5, 40.0, 42.0, 45.0, 48.0, 49.0, 49.5, .. 
           50.0, 50.5, 51.0, 52.0, 55.0, 60.0, 70.0, 80.0, 90.0];

h_c0 = [0.000, 0.000, 0.005, 0.020, 0.120, 0.230, 0.300, 0.320, 0.325, .. 
        0.280, 0.220, 0.180, 0.150, 0.110, 0.080, 0.060, 0.040, 0.030];
h_c1 = [0.000, 0.000, 0.000, 0.002, 0.040, 0.090, 0.140, 0.160, 0.165, .. 
        0.150, 0.140, 0.130, 0.120, 0.100, 0.080, 0.060, 0.040, 0.030];
h_c2 = [0.000, 0.000, 0.000, 0.000, 0.010, 0.030, 0.060, 0.070, 0.075, .. 
        0.072, 0.070, 0.068, 0.065, 0.060, 0.050, 0.040, 0.030, 0.020];
h_c5 = [0.000, 0.000, 0.000, 0.000, 0.000, 0.002, 0.005, 0.008, 0.010, .. 
        0.011, 0.012, 0.013, 0.015, 0.018, 0.020, 0.018, 0.015, 0.010];

// SIMULATION SLICES
idx0 = 1;
idx1 = round(1/dy) + 1;
idx2 = round(2/dy) + 1;
idx5 = round(5/dy) + 1;

sim0 = Z_conc(:, idx0)' * 1000;
sim1 = Z_conc(:, idx1)' * 1000;
sim2 = Z_conc(:, idx2)' * 1000;
sim5 = Z_conc(:, idx5)' * 1000;

clf();
plot(x_sim, sim0, "b-", "Thickness", 2);
plot(x_sim, sim1, "r-", "Thickness", 2);
plot(x_sim, sim2, "g-", "Thickness", 2);
plot(x_sim, sim5, "m-", "Thickness", 2);

// Paper
plot(h_axial, h_c0, "bo--", "MarkerSize", 2);
plot(h_axial, h_c1, "ro--", "MarkerSize", 2);
plot(h_axial, h_c2, "go--", "MarkerSize", 2);
plot(h_axial, h_c5, "mo--", "MarkerSize", 2);

//FORMATTING
xtitle("ADP Concentration Validation (Refined Alignment)", "Axial Position (um)", "Concentration (mM)");
legend(["Sim 0um", "Sim 1um", "Sim 2um", "Sim 5um", "Paper 0um", "Paper 1um", "Paper 2um", "Paper 5um"], "in_upper_right");

ax = gca();
ax.data_bounds = [0, 0; 80, 0.35]; 
xgrid(color("grey"));
