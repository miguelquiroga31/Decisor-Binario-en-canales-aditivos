%% PROYECTO III: DECISOR BINARIO EN CANALES ADITIVOS
% Universidad del Cauca - Facultad de Ingenieria Electronica y Telecomunicaciones
% Miguel Angel Quiroga Daza
% Canales usados: Uniforme, Normal (Gaussiano) y Laplaciano con varianza sigma^2

clear; clc; close all;
rng(42); % Semilla fija para reproducibilidad de resultados

%% 1. PARAMETROS GENERALES DEL SISTEMA
N = 1e6;                  % Numero de bits/simbolos a transmitir por punto de SNR
A = 1;                    % Amplitud de la constelacion binaria antipodal {-A, +A}
simbolos = [-A, A];       % Alfabeto binario real
gamma = mean(simbolos);   % Umbral de decision de distancia minima (gamma = 0)
Es = A^2;                 % Energia media de simbolo (y de bit, pues M = 2)

% Rango de SNR en dB para la simulacion (mismas varianzas para los 3 canales)
SNR_dB_sim = -2:1:12;
SNR_lin_sim = 10.^(SNR_dB_sim / 10);
sigma2_vec = Es ./ SNR_lin_sim;   % Vector de varianzas sigma^2 = A^2 / SNR

% Malla fina de SNR para graficar las curvas teoricas (RF1)
SNR_dB_teo = linspace(-2, 12, 2000);
SNR_lin_teo = 10.^(SNR_dB_teo / 10);

%% 2. GENERACION DE BITS Y MODULACION BINARIA (2-PAM)
% Secuencia binaria equiprobable: P(0) = P(1) = 0.5
bits_tx = randi([0, 1], 1, N);
% Mapeo: bit 0 -> -A, bit 1 -> +A
X = (2 * bits_tx - 1) * A;

%% 3. SIMULACION DE TRANSMISION EN LOS TRES CANALES
num_snr = length(SNR_dB_sim);
BER_sim_unif  = zeros(1, num_snr);
BER_sim_gauss = zeros(1, num_snr);
BER_sim_lap   = zeros(1, num_snr);

fprintf('Iniciando simulacion con N = %.0e bits por punto de SNR...\n\n', N);
fprintf('%7s | %9s | %10s | %10s | %10s\n', ...
        'SNR(dB)', 'sigma^2', 'BER Unif', 'BER Gauss', 'BER Lap');
fprintf('------------------------------------------------------------\n');

for k = 1:num_snr
    sigma2 = sigma2_vec(k);
    sigma  = sqrt(sigma2);

    % --- Canal 1: Ruido aditivo uniforme U(-a, a) con a = sqrt(3)*sigma ---
    a = sqrt(3) * sigma;
    Z_unif = a * (2 * rand(1, N) - 1);
    Y_unif = X + Z_unif;
    X_hat_unif = decisor_distancia_minima(Y_unif, simbolos);
    BER_sim_unif(k) = mean(X_hat_unif ~= X);

    % --- Canal 2: Ruido aditivo normal (gaussiano) N(0, sigma^2) ---
    Z_gauss = sigma * randn(1, N);
    Y_gauss = X + Z_gauss;
    X_hat_gauss = decisor_distancia_minima(Y_gauss, simbolos);
    BER_sim_gauss(k) = mean(X_hat_gauss ~= X);

    % --- Canal 3: Ruido aditivo laplaciano Laplace(0, b) con b = sigma/sqrt(2) ---
    % Generacion por transformada inversa de la CDF: Z = -b*sgn(U)*ln(1 - 2|U|)
    b = sigma / sqrt(2);
    u = rand(1, N) - 0.5;
    Z_lap = -b * sign(u) .* log(1 - 2 * abs(u));
    Y_lap = X + Z_lap;
    X_hat_lap = decisor_distancia_minima(Y_lap, simbolos);
    BER_sim_lap(k) = mean(X_hat_lap ~= X);

    fprintf('%7.1f | %9.5f | %10.2e | %10.2e | %10.2e\n', ...
            SNR_dB_sim(k), sigma2, BER_sim_unif(k), BER_sim_gauss(k), BER_sim_lap(k));
end

%% 4. EXPRESIONES TEORICAS DE BER 
% Canal Uniforme: Pb = 0.5*(1 - sqrt(SNR/3)) si SNR < 3; 0 si SNR >= 3
BER_teo_unif = max(0, 0.5 * (1 - sqrt(SNR_lin_teo / 3)));

% Canal Gaussiano: Pb = Q(sqrt(SNR)) = 0.5 * erfc(sqrt(SNR/2))
BER_teo_gauss = 0.5 * erfc(sqrt(SNR_lin_teo / 2));

% Canal Laplaciano: Pb = 0.5 * exp(-sqrt(2 * SNR))
BER_teo_lap = 0.5 * exp(-sqrt(2 * SNR_lin_teo));

%% 5. GRAFICA 1: CURVAS DE DESEMPENO BER vs SNR (TEORICA Y SIMULADA)
figure('Name', 'RF3.1 - BER vs SNR', 'Color', 'w', 'Position', [100, 100, 880, 560]);

% Curvas teoricas (lineas continuas)
semilogy(SNR_dB_teo, BER_teo_unif,  'b-',  'LineWidth', 1.8); hold on;
semilogy(SNR_dB_teo, BER_teo_gauss, 'r-',  'LineWidth', 1.8);
semilogy(SNR_dB_teo, BER_teo_lap,   'Color', [0.1, 0.6, 0.2], 'LineStyle', '-', 'LineWidth', 1.8);

% Puntos simulados (marcadores)
semilogy(SNR_dB_sim, BER_sim_unif,  'bo',  'MarkerSize', 7, 'LineWidth', 1.4);
semilogy(SNR_dB_sim, BER_sim_gauss, 'rs',  'MarkerSize', 7, 'LineWidth', 1.4);
semilogy(SNR_dB_sim, BER_sim_lap,   '^',   'Color', [0.1, 0.6, 0.2], 'MarkerSize', 7, 'LineWidth', 1.4);

% Linea de referencia del limite teorico del canal uniforme (SNR = 3 -> 4.77 dB)
xline(10*log10(3), '--k', 'SNR = 3 (4.77 dB): P_b Unif = 0', ...
      'LabelVerticalAlignment', 'bottom', 'LabelHorizontalAlignment', 'right', 'LineWidth', 1.1);

grid on;
xlim([min(SNR_dB_sim), max(SNR_dB_sim)]);
ylim([1e-5, 1]);
xlabel('SNR (dB)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Tasa de Error de Bit (BER / P_b)', 'FontSize', 12, 'FontWeight', 'bold');
title('Desempeno BER vs SNR en Canales Aditivos (Misma Varianza \sigma^2)', 'FontSize', 13);
legend({'Teorica - Uniforme', 'Teorica - Gaussiano', 'Teorica - Laplaciano', ...
        'Simulada - Uniforme', 'Simulada - Gaussiano', 'Simulada - Laplaciano'}, ...
        'Location', 'southwest', 'FontSize', 10);

%% 6. GRAFICA 2: FDP DE LAS MUESTRAS Yn ANTES DEL DECISOR CON UMBRAL
% Seleccion de un SNR de referencia para visualizar las FDP y el solapamiento
SNR_dB_pdf = 3;                      % 3 dB -> SNR lineal aprox. 2 (sigma^2 aprox. 0.5) con 6 no hay solapamiento
SNR_lin_pdf = 10^(SNR_dB_pdf / 10);
sigma2_pdf = Es / SNR_lin_pdf;
sigma_pdf  = sqrt(sigma2_pdf);

% Generacion de muestras Yn = Xn + Zn para el SNR elegido
a_pdf = sqrt(3) * sigma_pdf;
b_pdf = sigma_pdf / sqrt(2);

Z_u_pdf = a_pdf * (2 * rand(1, N) - 1);
Z_g_pdf = sigma_pdf * randn(1, N);
u_pdf   = rand(1, N) - 0.5;
Z_l_pdf = -b_pdf * sign(u_pdf) .* log(1 - 2 * abs(u_pdf));

Y_u_pdf = X + Z_u_pdf;
Y_g_pdf = X + Z_g_pdf;
Y_l_pdf = X + Z_l_pdf;

% Verificacion de varianzas empiricas en consola
fprintf('\nVerificacion de varianzas para Grafica FDP (SNR = %.1f dB):\n', SNR_dB_pdf);
fprintf('  Varianza teorica objetivo : %.5f\n', sigma2_pdf);
fprintf('  Var(Z_unif)  simulada     : %.5f\n', var(Z_u_pdf));
fprintf('  Var(Z_gauss) simulada     : %.5f\n', var(Z_g_pdf));
fprintf('  Var(Z_lap)   simulada     : %.5f\n', var(Z_l_pdf));

% Eje y para curvas teoricas de la FDP
y_grid = linspace(-4.5*A, 4.5*A, 1500);

% FDP condicionales ponderadas (0.5 * f_{Y|X}) y FDP total f_Y(y)
% 1) Uniforme
f_u_mA = 0.5 * (abs(y_grid + A) <= a_pdf) / (2 * a_pdf);
f_u_pA = 0.5 * (abs(y_grid - A) <= a_pdf) / (2 * a_pdf);
f_u_tot = f_u_mA + f_u_pA;

% 2) Gaussiano
f_g_mA = 0.5 * (1 / (sqrt(2*pi) * sigma_pdf)) * exp(-((y_grid + A).^2) / (2 * sigma2_pdf));
f_g_pA = 0.5 * (1 / (sqrt(2*pi) * sigma_pdf)) * exp(-((y_grid - A).^2) / (2 * sigma2_pdf));
f_g_tot = f_g_mA + f_g_pA;

% 3) Laplaciano
f_l_mA = 0.5 * (1 / (2 * b_pdf)) * exp(-abs(y_grid + A) / b_pdf);
f_l_pA = 0.5 * (1 / (2 * b_pdf)) * exp(-abs(y_grid - A) / b_pdf);
f_l_tot = f_l_mA + f_l_pA;

% Figura con los 3 canales alineados verticalmente respecto al umbral gamma = 0
figure('Name', 'RF3.2 - FDP de Yn antes del decisor', 'Color', 'w', 'Position', [150, 60, 860, 740]);
sgtitle(sprintf('FDP de las muestras Y_n = X_n + Z_n antes del decisor (SNR = %.1f dB, \\sigma^2 = %.3f)', ...
        SNR_dB_pdf, sigma2_pdf), 'FontSize', 13, 'FontWeight', 'bold');

% --- Subplot 1: Canal Uniforme ---
subplot(3, 1, 1);
histogram(Y_u_pdf, 120, 'Normalization', 'pdf', 'FaceColor', [0.75, 0.85, 0.98], 'EdgeColor', 'none'); hold on;
plot(y_grid, f_u_tot, 'b-',  'LineWidth', 1.8);
plot(y_grid, f_u_mA,  'r--', 'LineWidth', 1.2);
plot(y_grid, f_u_pA,  'm--', 'LineWidth', 1.2);
xline(gamma, '--k', 'Umbral \gamma = 0', 'LineWidth', 1.6, 'LabelHorizontalAlignment', 'right');
grid on; xlim([-4.5*A, 4.5*A]);
ylabel('f_Y(y)', 'FontWeight', 'bold');
title('Canal Aditivo Uniforme');
legend({'Histograma Y_n (simulado)', 'f_Y(y) teorica total', ...
        '0.5 f_{Y|X}(y|-A)', '0.5 f_{Y|X}(y|+A)'}, 'Location', 'northeast', 'FontSize', 8);

% --- Subplot 2: Canal Gaussiano ---
subplot(3, 1, 2);
histogram(Y_g_pdf, 140, 'Normalization', 'pdf', 'FaceColor', [0.98, 0.80, 0.80], 'EdgeColor', 'none'); hold on;
plot(y_grid, f_g_tot, 'r-',  'LineWidth', 1.8);
plot(y_grid, f_g_mA,  'b--', 'LineWidth', 1.2);
plot(y_grid, f_g_pA,  'm--', 'LineWidth', 1.2);
xline(gamma, '--k', 'Umbral \gamma = 0', 'LineWidth', 1.6, 'LabelHorizontalAlignment', 'right');
grid on; xlim([-4.5*A, 4.5*A]);
ylabel('f_Y(y)', 'FontWeight', 'bold');
title('Canal Aditivo Normal (Gaussiano)');

% --- Subplot 3: Canal Laplaciano ---
subplot(3, 1, 3);
histogram(Y_l_pdf, 160, 'Normalization', 'pdf', 'FaceColor', [0.78, 0.94, 0.82], 'EdgeColor', 'none'); hold on;
plot(y_grid, f_l_tot, 'Color', [0.1, 0.6, 0.2], 'LineWidth', 1.8);
plot(y_grid, f_l_mA,  'b--', 'LineWidth', 1.2);
plot(y_grid, f_l_pA,  'm--', 'LineWidth', 1.2);
xline(gamma, '--k', 'Umbral \gamma = 0', 'LineWidth', 1.6, 'LabelHorizontalAlignment', 'right');
grid on; xlim([-4.5*A, 4.5*A]);
xlabel('Muestra recibida y', 'FontWeight', 'bold');
ylabel('f_Y(y)', 'FontWeight', 'bold');
title('Canal Aditivo Laplaciano');

%% ========================================================================
%  FUNCION LOCAL: DECISOR DE DISTANCIA MINIMA
%  ========================================================================
function X_hat = decisor_distancia_minima(Y, simbolos)
    % Implementa literalmente: argmin_{s_i in simbolos} |Y_n - s_i|
    d0 = abs(Y - simbolos(1));   % Distancia al simbolo s0 = -A
    d1 = abs(Y - simbolos(2));   % Distancia al simbolo s1 = +A

    X_hat = repmat(simbolos(1), size(Y));
    X_hat(d1 <= d0) = simbolos(2);
end