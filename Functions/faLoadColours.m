function c = faLoadColours(iLoad, t)
%FALOADCOLOURS Colour family per load, shade within the family.
% ADDED 02/12 so faPlotExperiment and faPlotValidation use the same
% colours: load 1 = blues, 2 = oranges, 3 = greens, 4 = purples, 5 = greys.
%   c = faLoadColours(iLoad)     mid shade (one line per load)
%   c = faLoadColours(iLoad, t)  t = 0 lightest ... 1 darkest
% The lightest shades are kept dark enough to read on a white background.

if nargin < 2, t = 0.5; end
t = min(max(t, 0), 1);

%        light               dark
fam = { [0.40 0.65 0.92],   [0.03 0.19 0.45]     % blues
        [0.98 0.62 0.25],   [0.60 0.15 0.00]     % oranges
        [0.45 0.76 0.40],   [0.00 0.33 0.10]     % greens
        [0.70 0.55 0.85],   [0.30 0.08 0.45]     % purples
        [0.62 0.62 0.62],   [0.15 0.15 0.15] };  % greys
f = fam(1 + mod(iLoad - 1, size(fam, 1)), :);
c = (1 - t)*f{1} + t*f{2};
end
