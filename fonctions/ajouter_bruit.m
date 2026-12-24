function [y, sigma2] = ajouter_bruit(signal_canal, signal_emis, Nactives, R, EbN0_dB, p)
% Bruit blanc gaussien complexe, avec la formule du sujet :
%   Pne = N/Nactives * P / (2 * R * log2(M) * Eb/N0)     (par voie I et Q)
%   Nactives : nombre de porteuses non nulles
%   R        : rendement du code (1 sans codage), Eb etant l'energie par bit
%              d'information
% P est mesuree sur le signal EMIS : la mesurer apres le canal effacerait les
% evanouissements. sigma2 est la variance du bruit complexe apres la FFT.
    EbN0 = 10^(EbN0_dB/10);
    P    = mean(abs(signal_emis).^2);
    Pne  = p.N/Nactives * P / (2 * R * log2(p.M) * EbN0);
    bruit  = sqrt(Pne) * (randn(size(signal_canal)) + 1j*randn(size(signal_canal)));
    y      = signal_canal + bruit;
    sigma2 = p.N * 2 * Pne;     % la FFT somme N echantillons de variance 2*Pne
end
