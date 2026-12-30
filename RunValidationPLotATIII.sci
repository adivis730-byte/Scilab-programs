Im = 160; 
Jm = 200; 
x_length = 80;  // Simulation domain length
y_width = 100;  // Total width of the domain in um

// load data
path_conc = "C:\Users\adivi\Thrombin_transport_with_ATIII\bin\Thrombin_Concentration.dat";
if fileinfo(path_conc) <> [] then
    raw_data = fscanfMat(path_conc);
    Z_conc = matrix(raw_data, Im, Jm);
else
    error("Simulation data file not found.");
end

h_axial = [ ...
    35.0, 38.0, 39.0, 39.5, 39.9, ... 
    40.0, 40.05, 40.1, 40.3, 41.0, 43.0, ... 
    45.0, 47.0, 48.5, 49.5, 49.9, ... 
    50.0, 50.1, 50.3, 50.8, 51.5, 53.0, ... 
    55.0, 60.0, 68.0, 78.0, 90.0, 105.0, 120.0 ... 
];

h_c0 = [ ...
    0.0,  0.0,  0.0,  0.0,  0.0, ...
    0.02, 0.3,  0.8,  1.1,  1.3,  1.38, ... 
    1.42, 1.44, 1.45, 1.45, 1.45, ... 
    1.35, 0.6,  0.25, 0.12, 0.06, 0.03, ... 
    0.015, 0.008, 0.004, 0.001, 0.0, 0.0, 0.0 ...
];

h_c05 = [ ...
    0.0,  0.0,  0.0,  0.0,  0.0, ...
    0.0,  0.01, 0.04, 0.12, 0.28, 0.38, ... 
    0.42, 0.44, 0.46, 0.48, 0.48, ... 
    0.40, 0.30, 0.24, 0.16, 0.11, 0.08, ... 
    0.05, 0.03, 0.01, 0.005, 0.0, 0.0, 0.0 ...
];

h_c1 = [ ...
    0.0,  0.0,  0.0,  0.0,  0.0, ...
    0.0,  0.0,  0.0,  0.01, 0.05, 0.10, ... 
    0.14, 0.16, 0.18, 0.20, 0.20, ... 
    0.17, 0.15, 0.13, 0.10, 0.08, 0.06, ... 
    0.04, 0.02, 0.01, 0.0, 0.0, 0.0, 0.0 ...
];

// 1. Ensure Domain Constants are active
x_sim = linspace(0, x_length, Im); 
dy = y_width / (Jm - 2); // Standard mesh spacing (Jm-1)

// 2. Data Extraction (Simulation)
conv_factor = 1/1000000; 
idx0 = 1;                     // 0.0 um
idx1 = round(0.5/dy) + 1;     // 0.5 um
idx2 = round(1.0/dy) + 1;     // 1.0 um

sim0 = Z_conc(:, idx0)' * conv_factor;
sim05 = Z_conc(:, idx1)' * conv_factor; // Renamed for clarity
sim1 = Z_conc(:, idx2)' * conv_factor;

clf();

// 3. Plot Simulation Results (Solid Lines)
plot(x_sim, sim0, "b-", "Thickness", 2);
plot(x_sim, sim05, "r-", "Thickness", 2);
plot(x_sim, sim1, "g-", "Thickness", 2);

// 4. Plot Reference Points (Dashed Lines with Markers)
// Note: Variable names must match exactly what you defined above
plot(h_axial, h_c0, "bo--"); 
plot(h_axial, h_c05, "ro--"); // This was missing/mismatched in your snippet
plot(h_axial, h_c1, "go--");  // This was listed as h_c2 in your snippet

// 5. Legend and Formatting
// The order here must match the 6 plot calls above
legend(["Sim 0um", "Sim 0.5um", "Sim 1um", "Ref 0um", "Ref 0.5um", "Ref 1um"], "in_upper_right");

xtitle("Validation: Thrombin Concentration", "Axial Position (um)", "Concentration (units/ml)");

ax = gca();
ax.data_bounds = [0, 0; 80, 2.0]; // Set Y to 2.0 so legend doesn't block the peak
xgrid(color("grey"));
