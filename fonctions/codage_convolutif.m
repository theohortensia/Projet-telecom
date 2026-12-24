function bits_codes = codage_convolutif(bits, code)
% Codage convolutif avec fermeture du treillis et poinconnage.
    bits_codes = convenc([bits; zeros(code.memoire, 1)], code.treillis, code.motif);
end
