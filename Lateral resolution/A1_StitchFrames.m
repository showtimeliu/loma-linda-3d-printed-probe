clearvars; close all; 



str = 'Axial_1\';
strRoot = 'D:\Processed data\Loma Linda 3D printed probe\20250725 Rolloff lateral resolution img01\Lateral resolution\\';
strMatDir = sprintf('%s%smat\\', strRoot, str); 
strSave = sprintf('%s%sresult\\', strRoot, str);
mkdir(strSave); 

%% 

f1 = figure; 

listFolder = dir(fullfile(strMatDir, '*.mat')); 
pnNumbers = 1 : length(listFolder); 

dVel = 1.0e3;       % um/sec
dLineRate = 24414.0625;  % Hz
nDownSample = 1; 
dDistPerLine = nDownSample * (dVel / dLineRate);    % stage traveling distance per line


% pre-allocate stitched image
strMat = sprintf('%s%s', strMatDir, listFolder(1).name);
load(strMat, 'pdDepthProfiles');
pdIStitch = zeros(size(pdDepthProfiles, 1), size(pdDepthProfiles, 2) * length(pnNumbers) / nDownSample); 
pddBStitch = pdIStitch; 
pdSurfaceStitch = zeros(1, size(pdDepthProfiles, 2) * length(pnNumbers) / nDownSample); 
pdPeakStitch = zeros(1, size(pdDepthProfiles, 2) * length(pnNumbers) / nDownSample); 

ii = 1; 
for nNumber = pnNumbers

    strMat = sprintf('%s%s', strMatDir, listFolder(nNumber).name); 
    load(strMat, 'pdDepthProfiles'); 

    pdDepthProfiles(1:70, :) = repmat(pdDepthProfiles(71:80, :), [7, 1]); 
    pdI = abs(pdDepthProfiles(:, 1:nDownSample:end)) .^ 2; 
    pddB = 10 * log10(pdI); 
    nLines = size(pdI, 2); 

    % detect surface
    pdRefinedSurface = detectUSAFSurface(pdI); 
    pdPeak = zeros(1, size(pdI, 2));
    pdIFilt = imfilter(pdI, ones([16, 16])/(16*16), 'replicate');
    for xx = 1 : length(pdPeak)
        nSurf = round(pdRefinedSurface(xx)); 
        if nSurf > 0 && nSurf < size(pdI, 1)
            pdPeak(xx) = pdIFilt(nSurf, xx);
        end
    end
    clear xx nSurf; 

    % stitch image
    pdIStitch(:, (ii-1)*nLines+1 : ii * nLines) = pdI; 
    pddBStitch(:, (ii-1)*nLines+1 : ii * nLines) = pddB; 
    pdSurfaceStitch((ii-1)*nLines+1 : ii * nLines) = pdRefinedSurface; 
    pdPeakStitch((ii-1)*nLines+1 : ii * nLines) = pdPeak; 

    

    figure(f1); 
    imagesc(pddB, [40, 90]); colormap(gray); 
    hold on; plot(pdRefinedSurface, 'r'); 
    hold off;
    title(nNumber); 

    drawnow; 


    ii = ii + 1; 
end

save(sprintf('%sStitch.mat', strSave), 'pdIStitch', 'pdSurfaceStitch', 'pdPeakStitch', ...
    'dVel', 'dLineRate', 'nDownSample', 'dDistPerLine', '-v7.3'); 

%% load the intensity profile along translation direction 
close all;

f2 = figure; 
f3 = figure; 

% mkdir(strSave); 

load(sprintf('%sStitch.mat', strSave), 'pdSurfaceStitch', 'pdPeakStitch', 'dDistPerLine'); 

pdXAll = dDistPerLine * (0 : length(pdPeakStitch)-1); 

% pick out the edges for fitting
pnEdges = [175351, 230746, 258049, 285546, 312486, 340577, 367053, 422214, 558401];     % Axial_1 
% pnEdges = [194564, 249463, 276748, 304034, 331450, 358870, 386022, 441128, 577437];     % Axial_3 
% pnEdges = [316835, 338801, 349882, 360585, 371639, 382440, 393280, 415173, 469726];     % Axial_3_fast 
nWidth = 15000; 
pnEdgesLeft = pnEdges - nWidth; 
pnEdgesRight = pnEdges + nWidth - 1; 

figure(f2); 
plot(pdPeakStitch); 
hold on; 
for nn = 1 : length(pnEdges)
    xline(pnEdges(nn), 'r'); 
end
hold off; 
grid on; 

keyboard; 

nInterpX = 10000; 
pdSegX = zeros(length(pnEdges), nWidth * 2);
pdSegInt = zeros(length(pnEdges), nWidth * 2); 
pdSigmoidX = zeros(length(pnEdges), nInterpX); 
pdSigmoidY = zeros(length(pnEdges), nInterpX); 
pdSegGauss = zeros(length(pnEdges), nInterpX); 
pdReso = zeros(length(pnEdges), 1); 

for ii = 1 : length(pnEdges)
    pnRange = pnEdgesLeft(ii) : pnEdgesRight(ii); 
     
    pdX = pdXAll(pnRange); 
    pdY = pdPeakStitch(pnRange);
    pdSegX(ii, :) = pdX; 
    pdSegInt(ii, :) = pdY; 

    % fit to sigmoid
    [pdXFit, pdYFit, ~] = fitToSigmoid(pdX, pdY, nInterpX);
    pdSigmoidX(ii, :) = pdXFit; 
    pdSigmoidY(ii, :) = pdYFit; 

    % calculate the derivative 
    if pdYFit(1) <= pdYFit(end)
        pdGauss = gradient(pdYFit); 
    else
        pdGauss = gradient(-pdYFit); 
    end
    pdSegGauss(ii, :) = pdGauss; 


    % find FWHM (3dB below peak)
    pdGaussdB = 10 * log10(pdGauss); 
    dPeakVal = max(pdGaussdB); 
    dThreshold = dPeakVal - 3.0; 

    cross_idx = find(diff(sign(pdGaussdB - dThreshold)) ~= 0);
    if numel(cross_idx) >= 2
        x1 = interp1(pdGaussdB(cross_idx(1):cross_idx(1)+1), ...
                     pdXFit(cross_idx(1):cross_idx(1)+1), dThreshold);
        x2 = interp1(pdGaussdB(cross_idx(end):cross_idx(end)+1), ...
                     pdXFit(cross_idx(end):cross_idx(end)+1), dThreshold);
        dReso = x2 - x1;
    else
        width_um = NaN;
        warning('Could not find two threshold crossings.');
    end

    pdX12(ii, 1) = x1; 
    pdX12(ii, 2) = x2; 
    pdReso(ii) = dReso; 
    
end




figure(f3); 
tiledlayout(3, 3); 
for ii = 1 : length(pnEdges)
    nexttile; 
    plot(pdSegX(ii, :), pdSegInt(ii, :)); 
    hold on; plot(pdSigmoidX(ii, :), pdSigmoidY(ii, :)); 
    hold off;     
    grid on; 
    xlabel('X, \mum'); ylabel('intensity, a.u.'); 

    yyaxis right;
    plot(pdSigmoidX(ii, :), pdSegGauss(ii, :), 'LineWidth', 2);
    hold on; xline(pdX12(ii, 1), 'k--');
    hold on; xline(pdX12(ii, 2), 'k--');
    hold off; 
    
    title(sprintf('segment %d, FWHM: %0.1f \\mum', ii, pdReso(ii))); 
end

sgtitle(sprintf('lateral resolution (FWHM): %0.1f +- %0.1f \\mum', mean(pdReso), std(pdReso))); 


