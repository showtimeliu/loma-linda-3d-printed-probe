clearvars; close all; 



str = 'Axial_2\';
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
    fprintf('(%d/%d) stitching %s...\n', ii, length(pnNumbers), listFolder(nNumber).name); 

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

    

    % figure(f1); 
    % imagesc(pddB, [40, 90]); colormap(gray); 
    % hold on; plot(pdRefinedSurface, 'r'); 
    % hold off;
    % title(nNumber); 

    drawnow; 


    ii = ii + 1; 
end

save(sprintf('%sStitch.mat', strSave), 'pdIStitch', 'pdSurfaceStitch', 'pdPeakStitch', ...
    'dVel', 'dLineRate', 'nDownSample', 'dDistPerLine', '-v7.3'); 

