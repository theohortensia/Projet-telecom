function llr = transmission_ofdm(bits_codes, h, R, EbN0_dB, p)
% Chaine mapping -> OFDM -> canal h -> bruit -> OFDM inverse -> LLR, avec un
% canal parfaitement connu du recepteur. h = 1 donne le canal AWGN.
    signal     = ofdm_modulation(mapping_qpsk(bits_codes), p);
    [y, sigma2] = ajouter_bruit(filter(h, 1, signal), signal, p.Nu, R, EbN0_dB, p);
    Y   = ofdm_demodulation(y, p);
    Y   = Y(p.pos_donnees, :);
    H   = fft(h(:), p.N);
    H   = repmat(H(p.pos_donnees), 1, size(Y, 2));
    llr = llr_qpsk(Y, H, sigma2);
end
