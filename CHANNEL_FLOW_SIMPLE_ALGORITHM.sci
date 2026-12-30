// Program Parameters
imax = 100;
jmax = 10;
L1 = 10;
L2 = 0.1;
dx = L1 / (imax - 2);
dy = L2 / (jmax - 2);
rho = 1;
nu = 0.01;

// Relaxation Factors
Ustar_relaxation = 0.7;
Vstar_relaxation = 0.7;
Pdash_relaxation = 0.2;
omega_p = 0.9;

// Iteration parameters
Ustar_error = 1e-8;
Vstar_error = 1e-8;
Pdash_error = 1e-3;
SIMPLE_error = 1e-9;

// Initialize Arrays
U_star = zeros(imax - 1, jmax); 
V_star = zeros(imax, jmax - 1); 
P_star = zeros(imax, jmax); 
P_dash = zeros(imax, jmax); 

Ap_pressure = zeros(imax, jmax);
ae = zeros(imax, jmax); aw = zeros(imax, jmax);
as = zeros(imax, jmax); an = zeros(imax, jmax);
B_contiunity = zeros(imax, jmax);

Aeu = zeros(imax - 1, jmax); Awu = zeros(imax - 1, jmax);
Anu = zeros(imax - 1, jmax); Asu = zeros(imax - 1, jmax);
Aev = zeros(imax, jmax - 1); Awv = zeros(imax, jmax - 1);
Asv = zeros(imax, jmax - 1); Anv = zeros(imax, jmax - 1);

Apu = zeros(imax - 1, jmax); Apv = zeros(imax, jmax - 1);
bu = zeros(imax - 1, jmax); bv = zeros(imax, jmax - 1);

// Dirichlet Conditions
// --- U_star (Size: imax-1 x jmax) ---
u_inlet = 1;
U_star(1, 2:jmax-1) = u_inlet;             // Inlet (Left)
U_star(:, 1)        = 0;                   // Bottom Wall (No-slip)
U_star(:, jmax)     = 0;                   // Top Wall (No-slip)
U_star(imax-1, :)   = U_star(imax-2, :);   // Outlet (Zero-gradient)

// --- V_star (Size: imax x jmax-1) ---
V_star(1, :)        = 0;                   // Inlet (No vertical flow)
V_star(:, 1)        = 0;                   // Bottom Wall (On boundary)
V_star(:, jmax-1)   = 0;                   // Top Wall (On boundary)
V_star(imax, :)     = V_star(imax-1, :);   // Outlet (Zero-gradient)

// --- P_star (Size: imax x jmax) ---
P_star(1, :)    = P_star(2, :);            // Inlet (Zero-gradient)
P_star(imax, :) = 0;                       // Outlet (Fixed Pressure Reference)
P_star(:, 1)    = P_star(:, 2);            // Bottom Wall (Zero-gradient)
P_star(:, jmax) = P_star(:, jmax-1);       // Top Wall (Zero-gradient)

iterations = 0;
SIMPLE_ITERATIONS = 2000;

for h = 1 : SIMPLE_ITERATIONS
    iterations = iterations + 1;
    
    // Store old values for Implicit Relaxation
    U_old_SIMPLE = U_star;
    V_old_SIMPLE = V_star;

    // --- U* Momentum Coefficients ---
    for i = 2 : imax - 2
        for j = 2 : jmax - 1
            U_W = (U_star(i, j) + U_star(i - 1, j)) / 2.0;
            U_E = (U_star(i, j) + U_star(i + 1, j)) / 2.0;
            V_S = (V_star(i, j - 1) + V_star(i + 1, j - 1)) / 2.0;
            V_N = (V_star(i, j) + V_star(i + 1, j)) / 2.0;
            
            if (j == jmax - 1) then
                DN = nu * dx / (dy / 2.0); DS = nu * dx / dy;
            elseif ( j == 2) then
                DS = nu * dx / (dy / 2.0); DN = nu * dx / dy;
            else
                DS = nu * dx / dy; DN = DS;
            end
            DW = nu * dy / dx; DE = DW;
            
            FE = max(- U_E, 0) * dy * rho;
            FW = max(U_W, 0) * dy * rho;
            FN = max( - V_N, 0) * dx * rho;
            FS = max(V_S, 0) * dx * rho;
            
            Aeu(i, j) = DE + FE;
            Awu(i, j) = DW + FW;
            Asu(i, j) = DS + FS;
            Anu(i, j) = DN + FN;
            
            // ADDITION: IMPLICIT UNDER-RELAXATION
            Ap_sum = max(U_E, 0) * dy * rho + max(- U_W, 0) * dy * rho + max(- V_S, 0) * dx * rho + max(V_N, 0) * dx * rho + DE + DW + DS + DN;
            Apu(i, j) = Ap_sum / Ustar_relaxation;
            bu(i, j) = dy * (P_star(i, j) - P_star(i + 1, j)) + (1 - Ustar_relaxation) * Apu(i, j) * U_old_SIMPLE(i, j);
        end
    end
    
    // GS Solver for U*
    n = 0; ErrorU = 1;
    while (ErrorU > Ustar_error && n < 100)
        n = n + 1; U_old_iter = U_star;
        for i = 2 : imax - 2
            for j = 2 : jmax - 1
                U_star(i, j) = (Aeu(i, j)*U_star(i+1, j) + Awu(i, j)*U_star(i-1, j) + Anu(i, j)*U_star(i, j+1) + Asu(i, j)*U_star(i, j-1) + bu(i, j)) / Apu(i, j);
            end
        end
        printf("n: %d, ErrorU: %.6e\n", n, ErrorU);
        ErrorU = max(abs(U_star - U_old_iter));
    end


    // --- V* Momentum Coefficients ---
    for i = 2 : imax - 1
        for j = 2 : jmax - 2
            U_W = (U_star(i - 1, j) + U_star(i - 1, j + 1)) / 2.0;
            U_E = (U_star(i, j) + U_star(i, j + 1)) / 2.0;
            V_S = (V_star(i, j) + V_star(i, j - 1)) / 2.0;
            V_N = (V_star(i, j) + V_star(i, j + 1)) / 2.0;
            
            if (i == imax - 1) then
                DE = nu * dy / (dx / 2.0); DW = nu * dy / dx;
            elseif ( i == 2) then
                DW = nu * dy / (dx / 2.0); DE = nu * dy / dx;
            else
                DE = nu * dy / dx; DW = nu * dy / dx;
            end
            DN = nu * dx / dy; DS = nu * dx / dy;
            
            FE = max(- U_E, 0) * dy * rho;
            FW = max(U_W, 0) * dy * rho;
            FN = max( - V_N, 0) * dx * rho;
            FS = max(V_S, 0) * dx * rho;
            
            Aev(i, j) = DE + FE;
            Awv(i, j) = DW + FW;
            Asv(i, j) = DS + FS;
            Anv(i, j) = DN + FN;

            // ADDITION: IMPLICIT UNDER-RELAXATION
            Ap_sum_v = max(U_E, 0) * dy * rho + max(- U_W, 0) * dy * rho + max(- V_S, 0) * dx * rho + max(V_N, 0) * dx * rho + DE + DW + DS + DN;
            Apv(i, j) = Ap_sum_v / Vstar_relaxation;
            bv(i, j) = dx * (P_star(i, j) - P_star(i, j + 1)) + (1 - Vstar_relaxation) * Apv(i, j) * V_old_SIMPLE(i, j);
        end
    end
    
    // GS Solver for V*
    m = 0; ErrorV = 1;
    while (ErrorV > Vstar_error && m < 100)
        m = m + 1; V_old_iter = V_star;
        for i = 2 : imax - 1
            for j = 2 : jmax - 2
                V_star(i, j) = (Aev(i, j)*V_star(i+1, j) + Awv(i, j)*V_star(i-1, j) + Anv(i, j)*V_star(i, j+1) + Asv(i, j)*V_star(i, j-1) + bv(i, j)) / Apv(i, j);
            end
        end
        printf("m: %d, ErrorV: %.6e\n", m, ErrorV);
        ErrorV = max(abs(V_star - V_old_iter));
    end
    
    U_star(imax-1, :) = U_star(imax-2, :);   // Outlet U
    V_star(imax, :)   = V_star(imax-1, :);   // Outlet V
    U_star(:, [1, jmax]) = 0;                // Walls No-slip
    V_star(:, [1, jmax-1]) = 0;              // Walls No-slip
    
    // --- Continuity & P' Coefficients ---
    for i = 2 : imax - 1
        for j = 2 : jmax - 1
            B_contiunity(i, j) = rho * dy * (U_star(i, j) - U_star(i - 1, j)) + rho * dx * (V_star(i, j) - V_star(i, j - 1));
            
            if (i == imax - 1) then ae(i, j) = 0; else ae(i, j) = (rho * dy^2) / Apu(i, j); end
            if (i == 2) then aw(i, j) = 0; else aw(i, j) = (rho * dy^2) / Apu(i-1, j); end
            if (j == jmax - 1) then an(i, j) = 0; else an(i, j) = (rho * dx^2) / Apv(i, j); end
            if (j == 2) then as(i, j) = 0; else as(i, j) = (rho * dx^2) / Apv(i, j-1); end
            
            Ap_pressure(i, j) = ae(i, j) + aw(i, j) + an(i, j) + as(i, j);
        end
    end
    
    // --- Pressure Correction Loop ---
     // RESET P' EVERY ITERATION
    inner_iter_P = 1;
    p = 0;
    P_dash = zeros(imax, jmax);
    while inner_iter_P > Pdash_error
        p = p + 1;
        P_old_iter = P_dash;
        for i = 2 : imax - 1
            for j = 2 : jmax - 1
                Sum_Neighbors = ae(i, j)*P_dash(i+1, j) + aw(i, j)*P_dash(i-1, j) + an(i, j)*P_dash(i, j+1) + as(i, j)*P_dash(i, j-1);
                P_target = (Sum_Neighbors - B_contiunity(i, j)) / Ap_pressure(i, j);
                P_dash(i, j) = (1.0 - omega_p) * P_dash(i, j) + omega_p * P_target;
            end
        end
        P_dash(imax, :) = 0;                 // Outlet Dirichlet
        P_dash(1, :)    = P_dash(2, :);      // Inlet Neumann
        P_dash(:, 1)    = P_dash(:, 2);      // Bottom Neumann
        P_dash(:, jmax) = P_dash(:, jmax-1); // Top Neumann
        if (modulo(p, 20) == 0) then
            printf("p: %d, inner_iter_P: %.6e\n", p, inner_iter_P);
        end
        inner_iter_P = max(abs(P_dash - P_old_iter));
    end
    
    // --- Velocity Correction ---
    for i = 2 : imax - 2
        for j = 2 : jmax - 1
            U_star(i, j) = U_star(i, j) + (dy / Apu(i, j)) * (P_dash(i, j) - P_dash(i + 1, j));
        end
    end
    for i = 2 : imax - 1
        for j = 2 : jmax - 2
            V_star(i, j) = V_star(i, j) + (dx / Apv(i, j)) * (P_dash(i, j) - P_dash(i, j + 1));
        end
    end
    
    U_star(1, 2:jmax-1) = u_inlet;           // Inlet stays constant
    U_star(:, [1, jmax]) = 0;                // Wall No-slip
    V_star(:, [1, jmax-1]) = 0;              // Wall No-slip
    U_star(imax-1, :) = U_star(imax-2, :);   // Outlet gradient
    V_star(imax, :)   = V_star(imax-1, :);   // Outlet gradient
    
    // --- Pressure Update ---
    for i = 2 : imax - 1
        for j = 2 : jmax - 1
            P_star(i, j) = P_star(i, j) + Pdash_relaxation * P_dash(i, j);
        end
    end
    
    P_star(1, :)    = P_star(2, :);          // Inlet Neumann
    P_star(imax, :) = 0;                     // Outlet Dirichlet
    P_star(:, 1)    = P_star(:, 2);          // Bottom Neumann
    P_star(:, jmax) = P_star(:, jmax-1);     // Top Neumann
    
    Residual_Mass = max(abs(B_contiunity));
    printf("Iteration: %d, Residual: %.6e\n", iterations, Residual_Mass);
    if Residual_Mass < SIMPLE_error then break; end
end

// --- 1. Interpolate Velocities to Cell Centers ---
x_p = linspace(dx/2, L1 - dx/2, imax-2);
y_p = linspace(dy/2, L2 - dy/2, jmax-2);

U_plot = zeros(imax-2, jmax-2);
V_plot = zeros(imax-2, jmax-2);

for i = 1:imax-2
    for j = 1:jmax-2
        // Average staggered horizontal faces (U) and vertical faces (V)
        U_plot(i, j) = 0.5 * (U_star(i, j+1) + U_star(i+1, j+1));
        V_plot(i, j) = 0.5 * (V_star(i+1, j) + V_star(i+1, j+1));
    end
end

// --- 2. Calculate Stream Function (Psi) ---
Psi = zeros(imax-2, jmax-2);

// Integrate U along the left boundary to set the base for each row
for j = 2:jmax-2
    Psi(1, j) = Psi(1, j-1) + U_plot(1, j) * dy;
end

// Integrate V across the X-direction for the entire domain
for j = 1:jmax-2
    for i = 2:imax-2
        Psi(i, j) = Psi(i-1, j) - V_plot(i, j) * dx;
    end
end

// --- 3. Fixed Visualization ---
clf();
f = gcf();
f.color_map = jet(64); 

// --- Panel 1: Velocity Field ---
subplot(1, 3, 1);
champ(x_p, y_p, U_plot, V_plot); 
plot([0, L1], [L2, L2], "k-", "linewidth", 4); 
xtitle("Velocity Field", "X", "Y");
isoview on;

// --- Panel 2: Streamlines ---
subplot(1, 3, 2);
contour(x_p, y_p, Psi, 25); 
plot([0, L1], [L2, L2], "k-", "linewidth", 4); 
xtitle("Streamlines (Psi)", "X", "Y");
isoview on;

// --- Panel 3: Pressure Plot ---
subplot(1, 3, 3);
// contourf creates filled contours for a smooth "heat map" look
contourf(x_p, y_p, P_star, 20); 
colorbar(min(P_star), max(P_star)); // Adds a scale for the pressure values
plot([0, L1], [L2, L2], "k-", "linewidth", 4); 
xtitle("Pressure Distribution", "X", "Y");
isoview on;
