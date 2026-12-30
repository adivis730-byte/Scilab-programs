// --- YOUR ORIGINAL CODE (UNTOUCHED) ---
rho = 7750.0;Cp = 500.0;k = 16.2;L1 = 1;L2 = 1;imax = 20;jmax = 20;T0 = 30;T_wb = 100;T_sb = 200;T_eb = 300;T_nb = 400;Q_vol = 50000;
// initilize grid
dx = L1 / (imax - 2);dy = L2 / (jmax - 2);
alpha = k /(rho * Cp);dt = 1 * 0.25 * (dx * dy / alpha);
Q_gen = Q_vol * dx * dy;
dtc = T_nb - T_wb;

// Apply Boundary conditions
T(2 : imax - 1, 2 : jmax - 1) = T0;
T(1, 1 : jmax) = T_wb;
T(1 : imax, 1) = T_sb;
T(imax, 1 : jmax) = T_eb;
T(1 : imax, jmax) = T_nb;

unsteadiness_nd = 1;n = 0;epsilon = 0.0000001;
res_history = [];
while unsteadiness_nd >= epsilon
    n = n + 1;
    T_old = T;
    // flux in x direction
    for j = 2 : jmax -1;
        for i = 1 : imax -1;
            if (i == 1) | (i == imax -1) then
                qx_old(i, j) = -k * (T_old(i +1, j) - T_old(i, j)) / (dx / 2.0);
            else
                qx_old(i,j) = -k * (T_old(i +1, j) - T_old(i, j)) / dx;
            end
        end
    end
    
    // flux in y direction
    for j = 1 : jmax -1;
        for i = 2 : imax -1;
            if(j == 1) | (j == jmax -1) then
                qy_old(i,j) = -k * (T_old(i, j + 1) - T_old(i,j)) / (dy / 2.0);
            else
                 qy_old(i,j) = -k * (T_old(i, j + 1) - T_old(i,j)) / dy;
             end
         end
     end
     
     // Conduction calcultion
     for j = 2 : jmax - 1;
         for i = 2 : imax - 1;
             Q_cond_old(i, j) = (dy * (qx_old(i -1,j) - qx_old(i, j))) + (dx * (qy_old(i, j - 1) - qy_old(i, j)));
             T(i, j) = T_old(i, j) + (dt /(rho * Cp * dx * dy)) * (Q_cond_old(i, j) + Q_gen);
         end
     end
     
     unsteadiness = max(abs(T - T_old)) / dt;                                                                                                                                                                                                                              
     unsteadiness_nd = unsteadiness * L1 * L1 / (alpha * dtc);
     res_history(n) = unsteadiness_nd;
     if modulo(n,100) == 0 then
        printf(" TIME STEP NO %5d, unsteadiness_nd = %8.5e\n", n, unsteadiness_nd);
     end
end

// --- UPDATED PLOTTING SECTION ---

// Calculate Cell Centers for plotting
X_coords = linspace(0, L1, imax);
Y_coords = linspace(0, L2, jmax);

// 1. Analytical Solution Calculation (Fourier Series)
nx_a = 50; ny_a = 50; // Higher resolution for smooth analytical line
xa = linspace(0, L1, nx_a);
ya = linspace(0, L2, ny_a);
[XA, YA] = meshgrid(xa, ya);
T_ana = zeros(nx_a, ny_a);

// Part A: Internal Heat Source Contribution
for m = 1:2:81
    for nn = 1:2:81
        term = (16 * Q_vol) / (k * (%pi^4) * m * nn * ((m/L1)^2 + (nn/L2)^2));
        T_ana = T_ana + term * sin(m*%pi*XA/L1) .* sin(nn*%pi*YA/L2);
    end
end

// Part B: Boundary Condition Contribution (Superposition)
function Tw = wall_calc(L_main, L_cross, x, y, T_bc, mode)
    Tw = zeros(size(x,1), size(x,2));
    for n_idx = 1:1:60
        cn = (2 * T_bc * (1 - (-1)^n_idx)) / (n_idx * %pi);
        if mode == 1 then // Top/Bottom
            Tw = Tw + cn * (sinh(n_idx*%pi*y/L_main) ./ sinh(n_idx*%pi*L_cross/L_main)) .* sin(n_idx*%pi*x/L_main);
        else // Left/Right
            Tw = Tw + cn * (sinh(n_idx*%pi*x/L_main) ./ sinh(n_idx*%pi*L_cross/L_main)) .* sin(n_idx*%pi*y/L_main);
        end
    end
endfunction

T_ana = T_ana + wall_calc(L1, L2, XA, YA, T_nb, 1);           // North
T_ana = T_ana + wall_calc(L1, L2, XA, L2-YA, T_sb, 1);        // South
T_ana = T_ana + wall_calc(L2, L1, XA, YA, T_eb, 2);           // East
T_ana = T_ana + wall_calc(L2, L1, L1-XA, YA, T_wb, 2);        // West

// 2. Plotting Comparison
scf(1); clf();
// Mid-height index for your T (imax x jmax)
mid_j = round(jmax / 2);
// Mid-height index for T_ana (nx_a x ny_a)
mid_ja = round(ny_a / 2);

plot(X_coords, T(:, mid_j), 'r-'); // Numerical points
plot(xa, T_ana(mid_ja, :), 'b-');  // Analytical curve

xtitle("Centerline Temperature Profile at Y = 0.5", "X (m)", "Temperature (C)");
hl = legend(["Numerical (FDM)"; "Analytical (Series)"]);
xgrid();

// 3. Contour Comparison
scf(2); clf();
subplot(1,2,1);
contourf(X_coords, Y_coords, T, 10);
colorbar(min(T), max(T));
xtitle("Numerical Solution");
subplot(1,2,2);
contourf(xa, ya, T_ana', 10);
xtitle("Analytical Solution");
