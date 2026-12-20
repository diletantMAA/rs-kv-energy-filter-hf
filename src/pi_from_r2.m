function [Pi, LLR] = pi_from_r2(r2, EsN0)
%PI_FROM_R2 Мягкие вероятности символов по выходам квадратичных детекторов.
%   Некогерентный ортогональный M-FSK, N0 = 1:
%       L_j = log I0(2*sqrt(EsN0)*|r_j|),  Pi = softmax_j L_j
%   Совпадает с формулой, использованной в rslib.demod.
[~, ~, q] = size(r2);
x  = 2*sqrt(EsN0)*sqrt(r2);
lw = x + log(besseli(0, x, 1));
lw = lw - max(lw, [], 3);
Pi = exp(lw);
Pi = Pi ./ sum(Pi, 3);
if nargout > 1, LLR = lw; end
end
