function t_P = sta_lta(a_z, Fe, Tl, TL, Gamma, tO)

    % Convertir les durées en échantillons
    Nl = round(Tl * Fe);   % fenêtre courte (STA)
    NL = round(TL * Fe);   % fenêtre longue (LTA)

    a_z = a_z(:);
    L = length(a_z);

    % Initialisation
    STA = zeros(L, 1);
    LTA = zeros(L, 1);
    ratio = zeros(L, 1);

    % Calculs STA / LTA
    for n = NL + 1 : L - Nl
        STA(n) = mean(a_z(n : n + Nl - 1).^2);
        LTA(n) = mean(a_z(n - NL : n - 1).^2);

        if LTA(n) ~= 0
            ratio(n) = STA(n) / LTA(n);
        else
            ratio(n) = 0;
        end
    end

    % Détection
    idx = find(ratio > Gamma, 1, 'first');

    if isempty(idx)
        warning('Aucune onde P détectée : le ratio ne dépasse jamais le seuil Gamma.');
        t_P = NaN;
    else
        t_P = tO + (idx - 1) / Fe;
    end
end
