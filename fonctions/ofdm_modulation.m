function signal = ofdm_modulation(symboles, p, pilotes)
% Modulateur OFDM : placement sur les porteuses, IFFT, prefixe cyclique.
%   symboles : symboles des porteuses de donnees (multiple de p.Nu)
%   pilotes  : (optionnel) matrice 4 x nb de symboles OFDM ; 0 par defaut
    donnees = reshape(symboles, p.Nu, []);
    X = zeros(p.N, size(donnees, 2));       % une colonne = un symbole OFDM
    X(p.pos_donnees, :) = donnees;
    if nargin > 2
        X(p.pos_pilotes, :) = pilotes;
    end
    x = ifft(X, p.N, 1);
    x = [x(end-p.Ncp+1:end, :); x];         % recopie de la fin du symbole
    signal = x(:).';
end
