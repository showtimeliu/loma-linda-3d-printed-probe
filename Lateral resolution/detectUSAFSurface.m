function pdRefinedSurface = detectUSAFSurface(pdI)

% process initial surface 
pdIFilt = imfilter(pdI, ones([16, 16])/(16*16), 'replicate');
pdIFilt(1:40, :) = 0; 
% pdIFilt(345:375, :) = 0; 
% pdIFilt(500:520, :) = 0; 
nOffset = 0; 
pdICropped = pdIFilt(nOffset + 1 : end, :);

pdMin = min(pdICropped);
pdMax = max(pdICropped);
pdThreshold = pdMin + 0.5 * (pdMax - pdMin);
pdThreshold = repmat(pdThreshold, [size(pdICropped, 1), 1]);

pnSurfaceRaw = zeros(1, size(pdICropped, 2));
[pnX, pnY] = find(pdICropped > pdThreshold);
pnSurfaceRaw(flipud(pnY)) = flipud(pnX);
pnSurface = round(movmean(pnSurfaceRaw, 15))' + nOffset + 2;

clear nOffset pdICropped pdMin pdMax pdThreshold
clear pnSurfaceRaw pnX pnY pdIFilt; 

% rough fit on surface 
[~, nMax] = max(mean(pdI, 2, 'omitnan')); 
pnKeep = find(pnSurface > nMax - 50 & pnSurface < nMax + 50); 
pnSurfKeep = pnSurface(pnKeep); 

p = polyfit(pnKeep, pnSurfKeep, 2); 
pnSurfFit = round(polyval(p, (1:length(pnSurface)))); 
clear p nMax pnKeep pnSurfKeep;

% clean the image
pdIClean = 0 * pdI; 
for nLine = 1 : size(pdI, 2)
    nSurf = pnSurfFit(nLine)-0; 
    if nSurf-50 < 1
        pdIClean(1:nSurf+50, nLine) = pdI(1:nSurf+50, nLine);
    elseif nSurf+50 > size(pdI, 1)
        pdIClean(nSurf-50:end, nLine) = pdI(nSurf-50:end, nLine);
    else
        pdIClean(nSurf-50:nSurf+50, nLine) = pdI(nSurf-50:nSurf+50, nLine);
    end       
    
end
clear nSurf pdLineShift nLine; 

% refine surface detection 
nSpokeLength = 50; 

% pdNoise = pddB(600:800, :); pdNoise = pdNoise(:); 
% dMean = mean(pdNoise); dStd = std(pdNoise); 
dMean = 42; dStd = 1.5;
dThre = dMean + 5 * dStd;
clear dMean dStd; 

pddB = 10 * log10(pdI); 

pnRefinedIndex = nan(size(pnSurfFit)); 
pdRefinedSurfRaw = nan(size(pnSurfFit)); 
for nLine = 1 : length(pnSurfFit) 
    nMid = pnSurfFit(nLine);
    if nMid - nSpokeLength < 1
        pnZ = 1 : nMid + nSpokeLength;
    elseif nMid + nSpokeLength > size(pddB, 1)
        pnZ = nMid - nSpokeLength : size(pddB, 1);
    else
        pnZ = nMid - nSpokeLength : nMid + nSpokeLength;
    end
    
    pdSpoke = pddB(pnZ, nLine); 
         
    [dMax, nLoc] = max(pdSpoke); 
    nMax = pnZ(nLoc); 
    clear nLoc;    

    if dMax > dThre
        pnRefinedIndex(nLine) = nLine; 
        
        pnX = nMax - 7 : nMax + 7;
        try
            p = polyfit(pnX, pddB(pnX, nLine), 2);
            pdCurve = polyval(p, pnX);
            [~, nLoc] = max(pdCurve);

            pdRefinedSurfRaw(nLine) = pnX(nLoc);
        catch
            pdRefinedSurfRaw(nLine) = pnSurfFit(nLine);
        end
        clear nLoc; 
    end
    clear p; 
    
    % figure(f3); 
    % sp31 = subplot(1, 2, 1); 
    % imagesc(pddB, [30, 90]); colormap(sp31, 'gray'); 
    % hold on; plot(pnSurfFit, 'c'); 
    % hold on; plot([nLine, nLine], [pnZ(1), pnZ(end)], 'c', 'LineWidth', 2); 
    % hold off; 
    % 
    % subplot(1, 2, 2); 
    % plot(pnZ, pdSpoke); 
    % hold on; yline(dThre, 'r--'); 
    % if dMax > dThre
    %     % hold on; plot(nMax, dMax, 'r*');    
    %     hold on; plot(pnX, pdCurve, 'b', 'LineWidth', 2); 
    %     hold on; plot(pdRefinedSurf(nLine), dFitMax, 'r*'); 
    % end
    % hold off; 
    % ylim([30, 90]); 
    % title(nLine); 

    clear pnX pdCurve dFitMax; 

end
clear nMid nLine pnZ dThre; 

pdRefinedSurf = interp1(pnRefinedIndex(~isnan(pnRefinedIndex)), pdRefinedSurfRaw(~isnan(pdRefinedSurfRaw)), ...
(1: length(pnRefinedIndex)), 'linear', 'extrap');
pdRefinedSurface = movmean(pdRefinedSurf, 10); 



end