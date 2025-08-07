function [pdXFit, pdFit, p] = fitToSigmoid(pdX, pdY, nInterpX)

nMid = round(length(pdY) / 2); 

% define sigmoid model
if mean(pdY(1:nMid)) <= mean(pdY(nMid:end))
    sigmoid_model = @(p, x) p(1) + p(2) ./ (1 + exp(-p(3) * (x - p(4))));
else
    sigmoid_model = @(p, x) p(1) + p(2) ./ (1 + exp(p(3) * (x - p(4))));
end

% Initial guess: [baseline, height, steepness, center]
a0 = min(pdY);
b0 = max(pdY) - a0;
x0 = mean(pdX);
k0 = 10 / (max(pdX) - min(pdX));  % steeper initial guess
p0 = [a0, b0, k0, x0];

% Bounds
lb = [-Inf, 0, 0, min(pdX)];
ub = [Inf, Inf, Inf, max(pdX)];

% Fit using sigmoid model
p = lsqcurvefit(sigmoid_model, p0, pdX, pdY, lb, ub);

pdXFit = linspace(min(pdX), max(pdX), nInterpX); 
pdFit = sigmoid_model(p, pdXFit); 


end