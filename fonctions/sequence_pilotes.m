function pilotes = sequence_pilotes(Nsym)
% Symboles pilotes des Nsym symboles OFDM (matrice 4 x Nsym), pour les
% porteuses -21, -7, 7 et 21. Registre a decalage de l'embrouilleur
% (x^7 + x^4 + 1), initialise avec des 1.
    registre = ones(1, 7);
    pilotes  = zeros(4, Nsym);
    for n = 1:Nsym
        sortie   = xor(registre(7), registre(4));
        registre = [sortie registre(1:6)];
        pilotes(:, n) = (1 - 2*sortie) * [1; 1; 1; -1];
    end
end
