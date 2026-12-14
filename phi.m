function phi_vec = phi(p, station_positions, t_P_measured, vp)

    x = p(1:3).';   % row vector, like the station positions (a column would broadcast to a 3x3 matrix)
    t = p(4);
    S = size(station_positions, 1);
    phi_vec = zeros(S, 1);

    for s = 1:S
        d = norm(x - station_positions(s,:));
        phi_vec(s) = t - t_P_measured(s) + d / vp;
    end
    
end
