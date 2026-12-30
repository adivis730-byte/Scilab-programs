Im = 160; 
Jm = 200; 
x_length = 80;  // Simulation domain length
y_width = 100;  // Total width of the domain in um

// load data
path_conc = "C:\Users\adivi\Thrombin_transport\bin\Thrombin_Concentration.dat";
if fileinfo(path_conc) <> [] then
    raw_data = fscanfMat(path_conc);
    Z_conc = matrix(raw_data, Im, Jm);
else
    error("Simulation data file not found.");
end

//
x_sim = linspace(0, x_length, Im); 
dy = y_width / (Jm - 1);

// data paper
h_axial = [35.0, 38.5, 39.5, 40.0, 42.0, 45.0, 48.0, 49.5, .. 
           50.0, 50.5, 51.5, 53.0, 55.0, 60.0, 70.0, 80.0, 90.0];

h_c0 = [0.00, 0.00, 0.05, 0.20, 1.40, 2.80, 3.45, 3.65, .. 
        3.10, 2.50, 1.80, 1.40, 1.15, 0.85, 0.65, 0.50, 0.40];

h_c1 = [0.00, 0.00, 0.00, 0.02, 0.45, 1.10, 1.75, 1.95, .. 
        1.85, 1.70, 1.45, 1.25, 1.10, 0.85, 0.65, 0.50, 0.40];

h_c2 = [0.00, 0.00, 0.00, 0.00, 0.10, 0.35, 0.70, 0.85, .. 
        0.83, 0.81, 0.78, 0.73, 0.68, 0.58, 0.48, 0.40, 0.30];

// Conversion: (units/m^3) / 1,000,000 = units/ml
conv_factor = 1/1000000; 

idx0 = 1;
idx1 = round(1/dy) + 1;
idx2 = round(2/dy) + 1;

sim0 = Z_conc(:, idx0)' * conv_factor;
sim1 = Z_conc(:, idx1)' * conv_factor;
sim2 = Z_conc(:, idx2)' * conv_factor;

clf();
plot(x_sim, sim0, "b-", "Thickness", 2);
plot(x_sim, sim1, "r-", "Thickness", 2);
plot(x_sim, sim2, "g-", "Thickness", 2);

plot(h_axial, h_c0, "bo--", "MarkerSize", 2);
plot(h_axial, h_c1, "ro--", "MarkerSize", 2);
plot(h_axial, h_c2, "go--", "MarkerSize", 2);

// FORMATTING
xtitle("Validation: units/ml Comparison", "Axial Position (um)", "Concentration (units/ml)");
legend(["Sim 0um", "Sim 1um", "Sim 2um", "Ref 0um", "Ref 1um", "Ref 2um"], "in_upper_right");

ax = gca();
ax.data_bounds = [0, 0; 80, 4.0]; 
xgrid(color("grey"));
