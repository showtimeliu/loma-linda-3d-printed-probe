clearvars; close all; 

nLineLength = 2048; 
nZPPaddingFactor = 2; 

% strCalibration = 'E:\Bas\matlabprogs\LLtools\vs1\analysis\OCT\filestuff\calibration_pix2k.dat'; 
strCalibration ='C:\Users\OCTuser\Desktop\UCR\MATLAB 3D printed probe\calibration_20230331_Calibration_Coverslip_190293.mat';
% fp = fopen(strCalibration, 'r', 'l');
% pnCalibrationIndex = fread(fp, [1, nLineLength], 'int32');
% pdCalibrationZPPoint = fread(fp, [1, nLineLength*nZPPaddingFactor], 'double');
% fclose(fp);
load(strCalibration); 
clear pdK nZPFactor; 

% raw data 
strDir = 'E:\OCTdata\3DPrinted_OCT\img01\Sensitivity Rolloff\'; 
strDispersion = sprintf('%s20250725_3DP_SensitivityRolloff_3_103760.dat', strDir); 

[~, data] = readRawOni(strDispersion);      % reading Raw data
pdIMAQ = data.pdIMAQ;                       % taking IMAQ data
pdIMAQ = double(pdIMAQ);                    % converting int16 data to double

nNumberLines = size(pdIMAQ,2);
nLineLength = size(pdIMAQ,1);
nZPPaddingFactor = 2; 

% reference data 
% strDir = 'E:\OCTdata\ProbeOCTTest\img03\Sensitivity1\'; 
strReference = sprintf('%s20250725_3DP_SensitivityRolloff_3_Ref_103900.dat', strDir); 

[~, data] = readRawOni(strReference);      % reading Raw data
pdRef = data.pdIMAQ;                       % taking IMAQ data
pdRef = double(pdRef);                     % converting int16 data to double



% average down to one spectrum
pdIMAQMean = mean(pdIMAQ, 2); 
pdRefMean = mean(pdRef, 2); 

% round raw inteference data
nLeft = 64; 
nRight = nLineLength - nLeft + 1;
nRound = 32; 
pdMask = calculateMask(nLineLength, nLeft, nRight, nRound); 
clear nLeft nRight nRound; 

pdIMAQMasked = pdMask .* pdIMAQMean; 
pdRefMasked = pdMask .* pdRefMean; 
pdSpectrum = pdIMAQMasked - pdRefMasked; 
clear pdMask; 

figure, plot(pdSpectrum); 

% keyboard;

% apply calibration 
% zero-pad
nMidLength = size(pdSpectrum, 1) / 2 + 1;
pdFFT = fft(pdSpectrum);
pdZPFFT = zeros([nZPPaddingFactor*size(pdSpectrum, 1), size(pdSpectrum, 2)]);
pdFFT(nMidLength, :) = 0.5 * pdFFT(nMidLength, :);
pdZPFFT(1:nMidLength, :) = pdFFT(1:nMidLength, :);
pdZPFFT(end-nMidLength+2:end, :) = pdFFT(end-nMidLength+2:end, :);
pdZPSpectrum = real(ifft(pdZPFFT)) * nZPPaddingFactor;
clear pdFFT pdZPFFT;
% interpolation
pnIndex = nZPPaddingFactor * (0 : size(pdSpectrum, 1)-1)';
pdInterpolated = interp1(pdCalibrationZPPoint, pdZPSpectrum, pnIndex);
pdInterpolated(isnan(pdInterpolated)) = 0; 


% calculate fft 
pdFFT = fft(pdInterpolated); 

% keyboard;
% select peak 
nLeft = input('select peak (left): '); %166;
nRight = input('select peak (right): '); %184; 
nRound = input('select peak (round): '); % 8; 
pdWindow = calculateMask(nLineLength, nLeft, nRight, nRound);
clear nLeft nRight nRound;

pdFFTPeak = pdWindow .* pdFFT; 

% keyboard;

% inverse fft
pdPeakInterference = 2 * ifft(pdFFTPeak); 
pdPeakInterferenceReal = real(pdPeakInterference); 


% calculate phase ramp 
pdAngle = unwrap(angle(pdPeakInterference)); 
pnDispersionIndex = ((1 : nLineLength) - 1)'; 

% creat fit line
nLeft = 32; 
nRight = nLineLength - nLeft + 1; 
dSlope = ( pdAngle(nRight) - pdAngle(nLeft) ) / (nRight - nLeft); 
dOffset = pdAngle(nLeft) - dSlope * nLeft; 
pdFit = dSlope * (pnDispersionIndex + 1) + dOffset; 

% calculate dispersion mismatch
pdDifference = pdFit - pdAngle; 

pdDispersionReal = cos(pdDifference)'; 
pdDispersionImag = sin(pdDifference)'; 

% save dispersion mat file 
[~, strFile, ~] = fileparts(strDispersion); 
save(sprintf('dispersion_%s', strFile), 'pdDispersionReal', 'pdDispersionImag'); 



figure, plot(20*log10(abs(pdFFT(1 : nMidLength)))); 
hold on; plot(20*log10(abs(pdFFTPeak(1 : nMidLength)))); hold off; 
% 
% figure, plot(pdPeakInterferenceReal);

figure, 
plot(pnDispersionIndex, pdAngle); 
hold on; plot(pnDispersionIndex, pdFit, 'k'); hold off;  

figure, 
plot(unwrap(pdDifference)); 




















