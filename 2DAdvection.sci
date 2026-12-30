// 1. FUNCTIONS AT THE TOP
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

// 2. Parameters
rho = 1; Cp = 1; L1 = 1.0; L2 = 1.0; u = 1; v = 1;
T_wb = 1.0; T_sb = 0.0; T0 = 0.5;
epsilon = 0.000001;

// Grid initialization
imax = 20; jmax = 20;
dx = L1 / (imax - 2); dy = L2 / (jmax - 2);
mid_i = round(imax / 2);
x_coords = linspace(0, L1, imax);
y_coords = linspace(0, L2, jmax);
T_all_schemes = zeros(3, jmax); 

// --- START AUTOMATION LOOP ---
for s = 1:3
    scheme = s; 
    printf("\n>>> PROCESSING SCHEME %d <<<\n", scheme);

    T = zeros(imax, jmax);
    T(2 : imax - 1, 2 : jmax - 1) = T0;
    T(1, 1 : jmax) = T_wb;
    T(1 : imax, 1) = T_sb;

    dt = ((abs(u) / dx + (abs(v) / dy))) ^ -1;
    if (scheme == 2) then dt = (2/3) * dt;
    elseif (scheme == 3) then dt = (4/9) * dt; end

    mx_p = max(rho*u, 0); mx_m = min(rho*u, 0);
    my_p = max(rho*v, 0); my_m = min(rho*v, 0);
    unsteadiness_nd = 1;

    // --- YOUR ORIGINAL SOLVER LOGIC ---
    while unsteadiness_nd >= epsilon
        T(imax, 1 : jmax) = T(imax - 1, 1 : jmax);
        T(1 : imax, jmax) = T(1 : imax, jmax - 1);
        T_old = T + 0;
        
        for j = 2 : jmax - 1
            for i = 1 : imax - 1
                if (i == 1) | (i == imax - 1) then
                    Te_p = T_old(i, j); Te_m = T_old(i + 1, j);
                else
                    [w] = weights(scheme, i);
                    Te_p = w(1)*T_old(i+1,j) + w(2)*T_old(i,j) + w(3)*T_old(i-1,j);
                    Te_m = w(1)*T_old(i,j) + w(2)*T_old(i+1,j) + w(3)*T_old(i+2,j);
                end
                hx_old(i, j) = Cp * (mx_p * Te_p + mx_m * Te_m);
            end
        end
        for j = 1 : jmax - 1
            for i = 2 : imax - 1
                if (j == 1) | (j == jmax - 1) then
                    Tn_p = T_old(i, j); Tn_m = T_old(i, j + 1);
                else
                    [w] = weights(scheme, j);
                    Tn_p = w(1)*T_old(i,j+1) + w(2)*T_old(i,j) + w(3)*T_old(i,j-1);
                    Tn_m = w(1)*T_old(i,j) + w(2)*T_old(i,j+1) + w(3)*T_old(i,j+2);
                end
                hy_old(i, j) = Cp * (my_p * Tn_p + my_m * Tn_m);
            end
        end
        for j = 2 : jmax - 1
            for i = 2 : imax - 1
                Q_adv = (hx_old(i, j) - hx_old(i - 1, j)) * dy + (hy_old(i, j) - hy_old(i, j - 1)) * dx;
                T(i, j) = T_old(i, j) - (dt / (rho * Cp * dx * dy)) * Q_adv;
            end
        end
        unsteadiness_nd = max(abs(T - T_old))/dt;
    end
    T_all_schemes(s, :) = T(mid_i, :);

    // --- SGRAYPLOT VISUALIZATION ---
    scf(s); clf();
    Sgrayplot(x_coords, y_coords, T); 
    f = gcf(); f.color_map = jet(64); 
    colorbar(0, 1);
    xtitle("Sgrayplot: Scheme " + string(scheme), "X (m)", "Y (m)");
end

// --- ANALYTICAL SGRAYPLOT (Window 4) ---
scf(4); clf();
x_an = linspace(0, L1, 100); y_an = linspace(0, L2, 100);
T_an = zeros(100, 100);
for i = 1:100
    for j = 1:100
        if y_an(j) > x_an(i) then T_an(i, j) = 1.0; else T_an(i, j) = 0.0; end
    end
end
Sgrayplot(x_an, y_an, T_an);
f = gcf(); f.color_map = jet(64);
colorbar(0, 1);
xtitle("Analytical Sgrayplot (Exact)", "X", "Y");

// --- FINAL COMPARISON (Window 10) ---
scf(10); clf();
T_ana_line = zeros(1, jmax);
for j = 1:jmax
    if y_coords(j) > 0.5 then T_ana_line(j) = 1.0; else T_ana_line(j) = 0.0; end
end
plot(y_coords, T_ana_line, 'k--', 'LineWidth', 2);
plot(y_coords, T_all_schemes(1, :), 'r-');
plot(y_coords, T_all_schemes(2, :), 'g-');
plot(y_coords, T_all_schemes(3, :), 'b-');
hl = legend(['Analytical'; 'Scheme 1'; 'Scheme 2'; 'Scheme 3']);
xtitle("Centerline Comparison at X = 0.5", "Y Position", "Temperature");
xgrid();
