function Ijma = compute_JMA_intensity(acceleration, Fs, h)
    % Filtrage par convolution avec la réponse impulsionnelle

    % 2. Convolution
    a_filtree = zeros(size(acceleration));
    for i = 1:3
        a_filtree(:,i) = conv(acceleration(:,i), h, 'same');
    end

    % 3. Norme du vecteur d'accélération
    a_norm = sqrt(sum(a_filtree.^2, 2));

    % 4. a0 : valeur dépassée pendant 0.3 s au total (Shabestari et Yamazaki, 2001)
    a_tri = sort(a_norm, 'descend');
    a0 = a_tri(round(0.3 * Fs));

    % 5. Intensité JMA
    Ijma = 2 * log10(a0) + 0.94;
end
