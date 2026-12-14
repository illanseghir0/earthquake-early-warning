function [X, f, t] = stft(x, w, d, N_fft, Fs)
    x = x(:);       % assure que x = colonne
    w = w(:);       % assure que w = colonne

    L = length(x);
    M = floor((L - N_fft) / d) + 1;  % nbr de fenêtres
    X = zeros(N_fft, M);            % matrice de la STFT
    t = zeros(1, M);                % temps des centres de fenêtres

    for m = 0:M-1
        idx_start = 1 + m*d;
        idx_end = idx_start + N_fft - 1;

        x_win = x(idx_start:idx_end) .* w;       % application de la fenêtre
        X(:, m+1) = fftshift(fft(x_win));        % FFT centrée autour de 0 Hz
        t(m+1) = (idx_start + N_fft/2 - 1) / Fs;  % temps associé à la fenêtre
    end

    f = (-N_fft/2 : N_fft/2 - 1) * (Fs / N_fft);  % axe des fréquences centré autour de 0 Hz
end
