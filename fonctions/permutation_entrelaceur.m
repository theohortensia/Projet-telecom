function positions = permutation_entrelaceur(Ncbps, Nbpsc)
% Double entrelaceur 802.11a sur un symbole OFDM (section 2.3 du sujet).
% Le bit d'entree numero i sort a la position positions(i).
%   entrelacement     : sortie(positions, :) = entree
%   desentrelacement  : entree = sortie(positions, :)
    ke = 0:Ncbps-1;
    % Permutation 1 : bits consecutifs envoyes sur des porteuses eloignees
    k1 = (Ncbps/16) * mod(ke, 16) + floor(ke/16);
    % Permutation 2 : bits consecutifs a des positions differentes dans le
    % symbole de modulation (sans effet en BPSK et en QPSK, ou s = 1)
    s  = max(Nbpsc/2, 1);
    k2 = s*floor(k1/s) + mod(k1 + Ncbps - floor(16*k1/Ncbps), s);
    positions = k2 + 1;
end
