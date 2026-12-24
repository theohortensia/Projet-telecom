function p = parametres_wifi()
% Parametres de la couche physique IEEE 802.11a communs a tous les scripts.
    p.N   = 64;                 % nombre de porteuses (taille de l'IFFT)
    p.Nu  = 48;                 % nombre de porteuses de donnees
    p.Ncp = 16;                 % prefixe cyclique (800 ns)
    p.Fe  = 20e6;               % frequence d'echantillonnage = Rs (Hz)
    p.M   = 4;                  % ordre de la modulation : QPSK
    p.Nbpsc = log2(p.M);        % bits codes par sous-porteuse
    p.Ncbps = p.Nu * p.Nbpsc;   % bits codes par symbole OFDM (96)

    % Positions des porteuses, de -26 a 26 (figure 7 du sujet).
    % La porteuse 0 et les bords de bande restent a 0.
    p.porteuses_pilotes = [-21 -7 7 21];
    p.porteuses_donnees = setdiff([-26:-1 1:26], p.porteuses_pilotes);
    % Indice dans la FFT : les frequences negatives sont en fin de vecteur
    p.pos_pilotes = mod(p.porteuses_pilotes, p.N) + 1;
    p.pos_donnees = mod(p.porteuses_donnees, p.N) + 1;

    % Paquet : le canal est constant sur toute sa duree.
    % 27 symboles OFDM = 2592 bits codes = 4 mots de code LDPC de 648 bits.
    p.Nsym = 27;

    % Canal TGn Model B
    p.retards_ns    = [0 10 20 30 50 80 110 140 170];
    p.puissances_dB = [0 -5.4 -10.8 -16.2 -21.6 -27 -32.4 -37.8 -43.2];
end
