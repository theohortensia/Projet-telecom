function h = canal_tgn(p)
% Tire une realisation du canal multitrajets de Rayleigh, echantillonnee a Ts.
% Avec les parametres par defaut : TGn Model B.
    P = 10.^(p.puissances_dB/10);
    P = P / sum(P);                                  % puissance moyenne 1
    beta = sqrt(P/2) .* (randn(size(P)) + 1j*randn(size(P)));

    % Chaque trajet est ramene a l'echantillon le plus proche ; ceux qui
    % tombent sur le meme echantillon s'additionnent.
    retards = round(p.retards_ns*1e-9 * p.Fe);
    h = zeros(1, max(retards) + 1);
    for t = 1:length(P)
        h(retards(t)+1) = h(retards(t)+1) + beta(t);
    end
end
