function ml = compute_local_magnitude(accel, Fs, distance_km, depth_km)
    % accel : accélération sur les 3 axes (N x 3), en cm/s^2

    % accélération to déplacement
    v = cumtrapz((1/Fs), accel);
    disp = cumtrapz((1/Fs), v);

    % High-pass Butterworth d'ordre 2 à 0.5 Hz (mêmes coefficients que butter(2, 0.5/(Fs/2), 'high'))
    K = tan(pi * 0.5 / Fs);
    g = 1 / (1 + sqrt(2)*K + K^2);
    b = [1 -2 1] * g;
    a = [1, 2*(K^2 - 1)*g, (1 - sqrt(2)*K + K^2)*g];
    disp_hp = flipud(filter(b, a, flipud(filter(b, a, disp))));   % aller-retour : phase nulle

    % Module maximal du déplacement 3D, cm -> µm
    Amax_um = max(sqrt(sum(disp_hp.^2, 2))) * 1e4;

    % 4. Formule du document
    ml = 1.1235 * (log10(Amax_um) + log10(distance_km) + 1.9e-3 * distance_km - 5e-3 * depth_km - 0.02 );
end
