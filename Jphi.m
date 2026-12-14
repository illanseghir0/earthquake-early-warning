function J = Jphi(p, station_positions, vp)

    x = p(1:3)';
    S = size(station_positions, 1);
    J = zeros(S, 4);

    for s = 1:S
        dx = x - station_positions(s,:);   % assurer un vecteur ligne 1×3
        dist = norm(dx);

        if dist == 0
            grad = zeros(1,3);
        else
            grad = dx / dist;              % 1×3 / scalaire = 1×3
        end

        J(s,1:3) = grad / vp;              % 1×3 ← OK
        J(s,4) = 1;
    end

end
