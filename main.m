%% TS114 : Seismic Project - détection, localisation et impact d'un séisme
% Séisme du 7 avril 2011 au large de Miyagi (Japon), enregistré par 28 stations.
% Les données du cours sont téléchargées au premier lancement (get_data).

close all;
clear;
clc;

get_data();
load('recording1.mat');   % list(s) : sismo (N x 3, cm/s^2), LAT, LON, offset (s)
load('jma_filter.mat');   % jma_flt_coefs
Fs = 100;                 % Fréquence d'échantillonnage (Hz)
S = numel(list);

% Vérité terrain donnée dans le sujet
lat_vrai = 38.20; lon_vrai = 141.92; prof_vrai = 66; t_vrai = 3.4; ML_vrai = 7.2;

%% 3) Signal visualisation : 3.1) Time display (station 5)

sign_5 = list(5).sismo;
a_x = sign_5(:,1);
a_y = sign_5(:,2);
a_z = sign_5(:,3);
t = (0:length(a_z)-1) / Fs;    % Axe temporel en secondes

t_P5 = sta_lta(a_z, Fs, 1, 5, 2.5, 0);   % arrivée de l'onde P (détection STA/LTA, section 4.1)

figure('Name', 'seismogram');
sgtitle('Station 5 : ondes P et S');
subplot(2,1,1);
plot(t, a_z, 'b');
xline(t_P5, 'r--', 'Onde P (STA/LTA)', 'LineWidth', 2);
ylabel('a_z (cm/s^2)');
title('Composante verticale : les ondes P arrivent en premier');
grid on;
subplot(2,1,2);
plot(t, a_x, 'b');
xline(t_P5, 'r--', 'LineWidth', 2);
ylabel('a_x (cm/s^2)');
xlabel('Temps (s)');
title('Composante horizontale : les ondes S, plus tardives et plus fortes');
grid on;

%% 3.2) Time/frequency display

N_fft = 100;
d = 1;
w = 0.54 - 0.46*cos(2*pi*(0:N_fft-1)'/(N_fft-1));   % fenêtre de Hamming

[X1, f, t_stft] = stft(a_x, w, d, N_fft, Fs);
[X2, ~, ~] = stft(a_z, w, d, N_fft, Fs);
[X3, ~, ~] = stft(a_y, w, d, N_fft, Fs);
Sx1 = abs(X1).^2 / N_fft;
Sx2 = abs(X2).^2 / N_fft;
Sx3 = abs(X3).^2 / N_fft;

figure('Name', 'spectrogram');
subplot(2,1,1);
imagesc(t_stft, f, 10*log10(Sx2 + eps)); axis xy;
ylim([0 40]); clim(max(10*log10(Sx2(:) + eps)) + [-60 0]);   % 60 dB de dynamique colormap(jet); colorbar;
ylabel('Fréquence (Hz)');
title('Spectrogramme de a_z (ondes P)');
subplot(2,1,2);
imagesc(t_stft, f, 10*log10(Sx1 + eps)); axis xy;
ylim([0 40]); clim(max(10*log10(Sx1(:) + eps)) + [-60 0]); colormap(jet); colorbar;
xlabel('Temps (s)'); ylabel('Fréquence (Hz)');
title('Spectrogramme de a_x (ondes S)');

% Énergie par fenêtre (Parseval)
figure('Name', 'energy');
plot(t_stft, sum(Sx1, 1), 'b', t_stft, sum(Sx3, 1), 'g', t_stft, sum(Sx2, 1), 'r', 'LineWidth', 1.5);
xlabel('Temps (s)'); ylabel('Énergie');
title('Énergie par fenêtre temporelle');
legend('a_x (S)', 'a_y (S)', 'a_z (P)');
grid on;

%% 4) P-Wave detection and epicenter localization : 4.1) P-Wave detection

% Instant d'arrivée de l'onde P à chaque station, recalé sur l'horloge commune (offset de la station)
t_P = zeros(S, 1);
for s = 1:S
    t_P(s) = sta_lta(list(s).sismo(:,3), Fs, 1, 5, 2.5, list(s).offset);
end
fprintf('Onde P détectée à %d stations sur %d, entre %.1f s et %.1f s\n', sum(~isnan(t_P)), S, min(t_P), max(t_P));

%% 4.2) Estimation of the hypocenter localization

% Projection équirectangulaire centrée sur la zone étudiée
R = 6371e3;                    % rayon de la Terre (m)
lambda_0 = 142 * pi / 180;
phi_0 = 38 * pi / 180;
geo2xy = @(lon, lat) [R * (lon*pi/180 - lambda_0) * cos(phi_0), R * (lat*pi/180 - phi_0)];
xy2geo = @(x, y) [rad2deg(lambda_0 + x / (R * cos(phi_0))), rad2deg(phi_0 + y / R)];

valides = ~isnan(t_P);
pos = [geo2xy([list(valides).LON]', [list(valides).LAT]'), zeros(sum(valides), 1)];
tP_val = t_P(valides);

vp = 7300;                     % vitesse des ondes P (m/s)
tol = 1e-6;
max_iter = 1000;

[~, i1] = min(t_P);            % première station déclenchée
p0_list = {
    'Départ de référence (146°E, 36°N, -10 km)', [146, 36, -10e3];
    'Départ éloigné (130°E, 25°N)',              [130, 25, -10e3];
    'Altitude fausse (+10 km)',                  [146, 36, +10e3];
    'Sous la 1re station déclenchée',            [list(i1).LON, list(i1).LAT, -10e3]
};
alpha_list = [0.01, 0.1];

warning('off', 'MATLAB:rankDeficientMatrix');   % les départs qui divergent dégénèrent
figure('Name', 'gauss_newton');
tiledlayout(2, 2);
fprintf('\n--- Gauss-Newton : hypocentre selon le point de départ et l''amortissement ---\n');
for i = 1:size(p0_list, 1)
    nexttile;
    for alpha = alpha_list
        g = p0_list{i, 2};
        p0 = [geo2xy(g(1), g(2)), g(3), 0]';
        [p_est, J_cost] = gauss_newton(p0, pos, tP_val, vp, alpha, tol, max_iter);
        geo = xy2geo(p_est(1), p_est(2));
        if abs(geo(2)) > 90
            fprintf('%-42s alpha = %.2f : diverge\n', p0_list{i, 1}, alpha);
        else
            fprintf('%-42s alpha = %.2f : lat %.2f°, lon %.2f°, profondeur %.1f km, t = %.2f s\n', ...
                p0_list{i, 1}, alpha, geo(2), geo(1), -p_est(3)/1e3, p_est(4));
        end
        semilogy(J_cost, 'LineWidth', 1.5); hold on;
    end
    title(p0_list{i, 1});
    xlabel('Itérations'); ylabel('J(p_n)');
    legend('\alpha = 0.01', '\alpha = 0.1');
    grid on;
end
sgtitle('Convergence de Gauss-Newton');
warning('on', 'MATLAB:rankDeficientMatrix');

% Estimation finale : départ sous la première station déclenchée, alpha = 0.99
p0 = [geo2xy(list(i1).LON, list(i1).LAT), -10e3, 0]';
p_hyp = gauss_newton(p0, pos, tP_val, vp, 0.99, tol, 100);
geo_hyp = xy2geo(p_hyp(1), p_hyp(2));
prof_hyp = -p_hyp(3) / 1e3;
fprintf('\nHypocentre estimé : lat %.2f°, lon %.2f°, profondeur %.1f km, t = %.2f s\n', geo_hyp(2), geo_hyp(1), prof_hyp, p_hyp(4));
fprintf('Vérité terrain    : lat %.2f°, lon %.2f°, profondeur %.1f km, t = %.2f s\n', lat_vrai, lon_vrai, prof_vrai, t_vrai);

%% 5) Estimation of the earthquake impact : 5.1) JMA seismic intensity

I_JMA = zeros(S, 1);
for s = 1:S
    I_JMA(s) = compute_JMA_intensity(list(s).sismo, Fs, jma_flt_coefs);
end
noms = {'0', '1', '2', '3', '4', '5-', '5+', '6-', '6+', '7'};
niveau = discretize(I_JMA, [-inf 0.5 1.5 2.5 3.5 4.5 5.0 5.5 6.0 6.5 inf]);
fprintf('\n--- Intensité JMA ---\n');
for s = 1:S
    fprintf('Station %2d : I_JMA = %.2f (niveau %s)\n', s, I_JMA(s), noms{niveau(s)});
end

% Carte : stations colorées par intensité, épicentre estimé
fig = openfig('japan.fig', 'visible');
fig.Name = 'intensity_map';
hold on;
scatter([list.LON], [list.LAT], 70, I_JMA, 'filled', 'MarkerEdgeColor', 'k');
plot(geo_hyp(1), geo_hyp(2), 'p', 'MarkerSize', 22, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k');
colormap(gca, turbo); clim([0 7]);
c = colorbar; c.Label.String = 'I_{JMA}';
xlim([136 146]); ylim([34 42]);
xlabel('Longitude (°)'); ylabel('Latitude (°)');
title('Intensité JMA par station et épicentre estimé (étoile)');

%% 5.2) Magnitude locale M_L (stations à moins de 200 km de l'hypocentre)

D_km = vecnorm(pos - p_hyp(1:3)', 2, 2) / 1e3;
idx_val = find(valides);
ml_vals = [];
for k = find(D_km <= 200)'
    ml_vals(end+1) = compute_local_magnitude(list(idx_val(k)).sismo, Fs, D_km(k), prof_hyp); %#ok<SAGROW>
end
ML = mean(ml_vals);
fprintf('\nMagnitude locale M_L = %.2f sur %d stations (vérité terrain : %.1f)\n', ML, numel(ml_vals), ML_vrai);
