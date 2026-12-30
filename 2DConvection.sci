// --- 1. FUNCTIONS AT THE TOP ---
function [w]=weights(scheme, k)
    if (scheme == 1) then
        w(1) = 0; w(2) = 1; w(3) = 0;
    elseif (scheme == 2) then
        if (k == 2) then w(1) = 0; w(2) = 2; w(3) = -1;
        else w(1) = 0; w(2) = 3/2; w(3) = -1/2; end
    elseif (scheme == 3) then
        if (k == 2) then w(1) = 1/3; w(2) = 1; w(3) = -1/3;
        else w(1) = 3/8; w(2) = 6/8; w(3) = -1/8; end
    end 
endfunction

function [T_p, T_m]=Temp(w, T1, T2, T3, T4)
    T_p = w(1) * T3 + w(2) * T2 + w(3) * T1;
    T_m = w(1) * T2 + w(3) * T4 + w(2) * T3; 
endfunction

// --- 2. PARAMETERS ---
rho = 1; Cp = 1; u = 1; v = 0; Re = 100; Pr = 0.7;
k_therm = 1 / (Re * Pr); 
T0 = 0.0; T_wb = 1.0; T_nb = 0.0; T_sb = 0.0;
imax = 42; jmax = 12; L1 = 20.0; L2 = 1.0;
dx = L1 / (imax - 2); dy = L2 / (jmax - 2);
epsilon = 0.000001;

mid_i = round(imax / 2); // X-location for vertical slice
mid_j = round(jmax / 2); // Y-location for horizontal slice
x_vec = linspace(0, L1, imax);
y_vec = linspace(0, L2, jmax);

T_all_schemes = zeros(3, imax); 
T_vert_all = zeros(3, jmax); 

// --- 3. START AUTOMATION LOOP ---
for s = 1:3
    scheme = s;
    printf("\n>>> SOLVING CONVECTION-DIFFUSION: SCHEME %d <<<\n", scheme);

    T = zeros(imax, jmax);
    T(1, 1 : jmax) = T_wb; T(1 : imax, 1) = T_sb; T(1 : imax, jmax) = T_nb;
    T(2 : imax - 1, 2 : jmax - 1) = T0;

    t1 = (abs(u) / dx) + (abs(v) / dy);
    alpha = k_therm / (rho * Cp);
    t2 = 2 * alpha * (1 / (dx^2) + 1 / (dy^2));
    if (scheme == 1) then dt = (t1 + t2)^(-1);
    elseif (scheme == 2) then dt = ((3/2)*t1 + t2)^(-1);
    else dt = ((9/4)*t1 + t2)^(-1); end

    mx_p = max(rho*u, 0); mx_m = min(rho*u, 0);
    my_p = max(rho*v, 0); my_m = min(rho*v, 0);
    unsteadiness_nd = 1;

    while unsteadiness_nd >= epsilon
        T(imax, 1 : jmax) = T(imax - 1, 1 : jmax);
        T_old = T + 0;
        // Conduction
        for j = 2:jmax-1; for i = 1:imax-1
            if (i==1)|(i==imax-1) then qx_old(i,j)=-k_therm*(T_old(i+1,j)-T_old(i,j))/(dx/2);
            else qx_old(i,j)=-k_therm*(T_old(i+1,j)-T_old(i,j))/dx; end
        end; end
        for j = 1:jmax-1; for i = 2:imax-1
            if (j==1)|(j==jmax-1) then qy_old(i,j)=-k_therm*(T_old(i,j+1)-T_old(i,j))/(dy/2);
            else qy_old(i,j)=-k_therm*(T_old(i,j+1)-T_old(i,j))/dy; end
        end; end
        // Advection X
        for j = 2:jmax-1; for i = 1:imax-1
            if(i==1)|(i==imax-1) then Tx_p=T_old(i,j); Tx_m=T_old(i+1,j);
            else [w]=weights(scheme,i); [Tx_p,Tx_m]=Temp(w,T_old(i-1,j),T_old(i,j),T_old(i+1,j),T_old(i+2,j)); end
            hx_old(i,j) = Cp * (mx_p*Tx_p + mx_m*Tx_m);
        end; end
        // Advection Y
        for j = 1:jmax-1; for i = 2:imax-1
            if(j==1)|(j==jmax-1) then Ty_p=T_old(i,j); Ty_m=T_old(i,j+1);
            else [w]=weights(scheme,j); [Ty_p,Ty_m]=Temp(w,T_old(i,j-1),T_old(i,j),T_old(i,j+1),T_old(i,j+2)); end
            hy_old(i,j) = Cp * (my_p*Ty_p + my_m*Ty_m);
        end; end
        // Solve
        for i = 2:imax-1; for j = 2:jmax-1
            Q_adv = (hx_old(i,j)-hx_old(i-1,j))*dy + (hy_old(i,j)-hy_old(i,j-1))*dx;
            Q_cnd = (qx_old(i-1,j)-qx_old(i,j))*dy + (qy_old(i,j-1)-qy_old(i,j))*dx;
            T(i,j) = T_old(i,j) + (dt/(rho*Cp*dx*dy))*(-Q_adv + Q_cnd);
        end; end
        unsteadiness_nd = max(abs(T - T_old))/dt;
    end
    
    T_all_schemes(s, :) = T(:, mid_j)'; // Horizontal slice
    T_vert_all(s, :) = T(mid_i, :);    // Vertical slice at L1/2

    scf(s); clf();
    Sgrayplot(x_vec, y_vec, T); f = gcf(); f.color_map = jet(64); colorbar(0, 1);
    xtitle("Numerical Result: Scheme " + string(scheme), "X (m)", "Y (m)");
end

// --- 4. ANALYTICAL SOLUTION ---
T_analyt = zeros(imax, jmax);
for i = 1:imax; for j = 1:jmax
    Ta_sum = 0; alpha_val = k_therm / (rho * Cp);
    for m = 1:100
        n_pi = (2*m - 1) * %pi / L2;
        lambda = (n_pi^2 * alpha_val) / u; 
        Ta_sum = Ta_sum + (4 / ((2*m - 1) * %pi)) * exp(-lambda * x_vec(i)) * sin(n_pi * y_vec(j));
    end
    T_analyt(i,j) = Ta_sum;
end; end

scf(4); clf();
Sgrayplot(x_vec, y_vec, T_analyt); f = gcf(); f.color_map = jet(64); colorbar(0, 1);
xtitle("Analytical Temperature Distribution", "X (m)", "Y (m)");

// --- 5. HORIZONTAL COMPARISON (Window 10) ---
scf(10); clf();
plot(x_vec, T_analyt(:, mid_j), 'k--', 'LineWidth', 2); 
plot(x_vec, T_all_schemes(1, :), 'r-'); plot(x_vec, T_all_schemes(2, :), 'g-'); plot(x_vec, T_all_schemes(3, :), 'b-');
hl = legend(['Analytical'; 'Scheme 1'; 'Scheme 2'; 'Scheme 3']);
xtitle("Horizontal Centerline (Y = 0.5m)", "X Position (m)", "Temperature"); xgrid();

// --- 6. VERTICAL COMPARISON (Window 11) ---
scf(11); clf();
plot(y_vec, T_analyt(mid_i, :), 'k--', 'LineWidth', 2); 
plot(y_vec, T_vert_all(1, :), 'r-'); plot(y_vec, T_vert_all(2, :), 'g-'); plot(y_vec, T_vert_all(3, :), 'b-');
hl = legend(['Analytical'; 'Scheme 1'; 'Scheme 2'; 'Scheme 3']);
xtitle("Vertical Centerline (X = 10.0m)", "Y Position (m)", "Temperature"); xgrid();
