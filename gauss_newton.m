function [p_est, J_values] = gauss_newton(p0, station_positions, t_P_measured, vp, alpha, tol, max_iter)

    p = p0;
    J_values = zeros(max_iter, 1);      % Historique du coût

    for k = 1:max_iter
        % Calcul vecteur Phi(p) et de Jphi
        Phi_p = phi(p, station_positions, t_P_measured, vp);
        J_p   = Jphi(p, station_positions, vp);

        % Maj Gauss-Newton amortie
        delta = J_p \ Phi_p;   % moindres carrés par QR : (J'J)^-1 J'Phi, sans élever le conditionnement au carré
        p_new = p - alpha * delta;

        % Stockage coût
        J_values(k) = sum(Phi_p.^2);

        % Critère de convergence
        if norm(p_new - p) < tol
            J_values = J_values(1:k); % Tronquer si convergé tôt
            break;
        end

        p = p_new;
    end

    p_est = p;
end
