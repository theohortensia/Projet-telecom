function symboles = mapping_qpsk(bits)
% Mapping QPSK de Gray, puissance 1 : bit 0 -> +1, bit 1 -> -1.
% Le premier bit de chaque paire va sur la voie I, le second sur la voie Q.
    paires   = reshape(bits, 2, []);
    symboles = ((1 - 2*paires(1,:)) + 1j*(1 - 2*paires(2,:))) / sqrt(2);
end
