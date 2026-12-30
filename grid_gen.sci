// ====================================================================
// Generalized Elliptic Grid Generator (Poisson/Laplace Solver)
// ====================================================================
// This code solves the Poisson equations for grid generation:
// a(x_zz) - 2b(x_zn) + c(x_nn) + J^2(P*x_z + Q*x_e) = 0
// ====================================================================

clear; clc; clf();

// --- 1. Global Parameters ---
Nx = 81;        // Number of points in axial direction
Ny = 25;        // Number of points in radial direction
del_z = 1.0;    // Computational spacing (zeta)
del_n = 1.0;    // Computational spacing (eta)
L = 10.0;       // Length of artery
D = 1.0;        // Diameter

// --- 2. Initialize Geometry ---
function [x, y] = init_grid(Nx, Ny, L, D)
    x = zeros(Ny, Nx); y = zeros(Ny, Nx);
    for j = 1:Nx
        // Bottom Boundary (Axis of symmetry)
        x(1, j) = (j-1) * (L/(Nx-1));
        y(1, j) = 0; 
        
        // Top Boundary (Stenosed Wall)
        x(Ny, j) = x(1, j);
        dist_from_mid = x(1, j) - (L/2);
        y(Ny, j) = (D/2) - 0.2 * exp(-(dist_from_mid^2)/0.5); 
    end
    
    // Algebraic Initial Guess (Linear Interpolation)
    for i = 2:Ny-1
        for j = 1:Nx
            x(i, j) = x(1, j);
            y(i, j) = y(1, j) + (i-1)*(y(Ny, j)-y(1, j))/(Ny-1);
        end
    end
endfunction

// --- 3. Grid Generation Solver ---
function [x, y, J] = solve_elliptic_grid(x, y, max_iter, tol)
    [Ny, Nx] = size(x);
    xnew = x; ynew = y;
    J = zeros(Ny, Nx);
    
    // Control Functions (P and Q)
    // Set to non-zero values to cluster points toward boundaries
    P = zeros(Ny, Nx); 
    Q = zeros(Ny, Nx); 

    printf("Starting Elliptic Solver...\n");
    
    for iter = 1:max_iter
        maxerr = 0;
        for i = 2:Ny-1
            for j = 2:Nx-1
                // --- A. First Order Metrics ---
                xz = (x(i, j+1) - x(i, j-1)) / (2 * del_z);
                xn = (x(i+1, j) - x(i-1, j)) / (2 * del_n);
                yz = (y(i, j+1) - y(i, j-1)) / (2 * del_z);
                yn = (y(i+1, j) - y(i-1, j)) / (2 * del_n);

                // --- B. Transformation Coefficients ---
                alpha = xn^2 + yn^2;
                beta  = xz*xn + yz*yn;
                gamma = xz^2 + yz^2;
                detJ  = xz*yn - xn*yz; // Jacobian
                J(i,j) = detJ;

                // --- C. Finite Difference Stencil (Successive Over-Relaxation) ---
                // Cross-derivative term (the 'b' term)
                x_zn = (x(i+1, j+1) - x(i-1, j+1) - x(i+1, j-1) + x(i-1, j-1)) / (4 * del_z * del_n);
                y_zn = (y(i+1, j+1) - y(i-1, j+1) - y(i+1, j-1) + y(i-1, j-1)) / (4 * del_z * del_n);

                // Denominator for Gauss-Seidel
                denom = 2 * (alpha/del_z^2 + gamma/del_n^2);

                // Calculate New Coordinates
                // This includes the Poisson control terms (P and Q)
                x_rhs = (alpha/del_z^2)*(x(i,j+1) + x(i,j-1)) + ...
                        (gamma/del_n^2)*(x(i+1,j) + x(i-1,j)) - ...
                        2*beta*x_zn + (detJ^2)*(P(i,j)*xz + Q(i,j)*xn);
                
                y_rhs = (alpha/del_z^2)*(y(i,j+1) + y(i,j-1)) + ...
                        (gamma/del_n^2)*(y(i+1,j) + y(i-1,j)) - ...
                        2*beta*y_zn + (detJ^2)*(P(i,j)*yz + Q(i,j)*yn);

                xnew(i,j) = x_rhs / denom;
                ynew(i,j) = y_rhs / denom;

                // Error tracking
                err = max(abs(xnew(i,j)-x(i,j)), abs(ynew(i,j)-y(i,j)));
                if err > maxerr then maxerr = err; end
                
                // Update immediately (Gauss-Seidel)
                x(i,j) = xnew(i,j);
                y(i,j) = ynew(i,j);
            end
        end
        
        if (modulo(iter, 100) == 0) then
            printf("  Iteration: %d | Max Error: %e\n", iter, maxerr);
        end
        if (maxerr < tol) then break; end
    end
    printf("Grid Generation Complete. Iterations: %d\n", iter);
endfunction

// --- 4. Main Execution ---
[x_init, y_init] = init_grid(Nx, Ny, L, D);
[x_final, y_final, Jacobian] = solve_elliptic_grid(x_init, y_init, 2000, 1e-7);

// --- 5. Visualization ---
subplot(2,1,1);
for i = 1:Ny; plot(x_final(i,:), y_final(i,:), 'b-'); end
for j = 1:Nx; plot(x_final(:,j), y_final(:,j), 'r-'); end
xtitle("Generalized Curvilinear Grid (Stenosed Artery)", "Axial (z)", "Radial (r)");
set(gca(), "isoview", "on"); // Maintain aspect ratio

subplot(2,1,2);
colorbar;
xtitle("Jacobian (Cell Area) Distribution");
