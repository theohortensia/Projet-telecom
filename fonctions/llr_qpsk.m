function llr = llr_qpsk(Y, H, sigma2)
% Demodulation souple : LLR = log( P(bit=0|Y) / P(bit=1|Y) ), donc un LLR
% positif designe un bit 0.
% En QPSK Gray, les deux voies sont independantes et l'expression exacte se
% simplifie en 2*sqrt(2)/sigma2 * Re(conj(H)*Y) (Im pour le second bit).
% conj(H)*Y = |H|^2 * (Y/H) : c'est la sortie du ZFE ponderee par la fiabilite
% |H|^2 de la porteuse.
    Z   = conj(H) .* Y;
    Z   = Z(:).';
    llr = 2*sqrt(2)/sigma2 * reshape([real(Z); imag(Z)], [], 1);
end
