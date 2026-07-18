function alpha = cfar_alpha(N, Pfa)
%CFAR_ALPHA CA-CFAR threshold multiplier for a target false alarm rate.
%
%   ALPHA = CFAR_ALPHA(N, PFA) computes the threshold multiplier for a
%   cell-averaging CFAR detector with N total reference cells operating
%   on exponentially distributed (single-look, complex-Gaussian) power
%   samples, to achieve a per-cell false alarm probability PFA:
%
%       alpha = N * (Pfa^(-1/N) - 1)
%
%   With N = 32 and Pfa = 1e-6, ALPHA ~= 17.2776.

    if nargin < 1 || isempty(N),   N   = 32;   end
    if nargin < 2 || isempty(Pfa), Pfa = 1e-6;  end

    alpha = N * (Pfa^(-1/N) - 1);

end
