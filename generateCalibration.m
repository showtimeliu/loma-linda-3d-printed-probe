clearvars; close all; 

strDir = 'E:\Raw data\1310 Loma Linda test\20230331 Loma Linda probe test with Thorlabs base unit\Calibration_Coverslip\'; 
strCalibration = sprintf('%s20230331_Calibration_Coverslip_190293.dat', strDir); 

[~, data] = readRawOni(strCalibration);     % reading Raw data
pdIMAQ = data.pdIMAQ;                       % taking IMAQ data
pdIMAQ = double(pdIMAQ);                    % converting int16 data to double

nNumberLines = size(pdIMAQ,2);
nLineLength = size(pdIMAQ,1);

% average down to one spectrum
pdIMAQMean = mean(pdIMAQ, 2); 

% round raw inteference data
nLeft = 64; 
nRight = nLineLength - nLeft + 1;
nRound = 32; 
pdMask = calculateMask(nLineLength, nLeft, nRight, nRound); 
clear nLeft nRight nRound; 

pdIMAQMasked = pdMask .* pdIMAQMean; 
clear pdMask; 

% calculate fft
pdFFT = fft(pdIMAQMasked); 

% select peak 
nLeft = 73;
nRight = 145; 
nRound = 32; 
pdWindow = calculateMask(nLineLength, nLeft, nRight, nRound);
clear nLeft nRight nRound;

pdFFTPeak = pdWindow .* pdFFT; 

% inverse fft
pdPeakInterference = 2 * ifft(pdFFTPeak); 
pdPeakInterferenceReal = real(pdPeakInterference); 

% calculate phase ramp 
pdAngle = unwrap(angle(pdPeakInterference)); 
pnCalibrationIndex = ((1 : nLineLength) - 1)'; 


% adjust variables to match zero-padded length 
nZPFactor = 2; 
pdZPIndex = ((1 : nLineLength * nZPFactor)-1)' / nZPFactor; 
pnZPCalibrationIndex = ((1 : nLineLength * nZPFactor) - 1)';
pdZPAngle = interp1(pnCalibrationIndex, pdAngle, pdZPIndex, 'spline'); 

% create fit line 
nLeft = 1; 
nRight = nLineLength * nZPFactor - nLeft + 1;
dSlope = (pdZPAngle(nRight) - pdZPAngle(nLeft)) / (nRight - nLeft);
dOffset = pdZPAngle(nLeft) - dSlope * nLeft;
pdZPFit = dSlope * (pnZPCalibrationIndex + 1) + dOffset;


% calculate evenly k-spaced positions  
pdZPError = pdZPAngle - pdZPFit; 
pdZPError(1) = 0; 
pdCalibrationZPPoint = pnZPCalibrationIndex + pdZPError / dSlope; 


% save calibration mat file 
[~, strFile, ~] = fileparts(strCalibration); 
save(sprintf('calibration_%s', strFile), 'pnCalibrationIndex', 'pdCalibrationZPPoint', 'nZPFactor'); 



% figure, plot(pdIMAQMasked); 
% 
% figure, plot(20*log10(abs(pdFFT))); 
% hold on; plot(20*log10(abs(pdFFTPeak))); hold off; 

% figure, plot(pdPeakInterferenceReal);
% 
figure, plot(pdZPAngle); 
hold on; plot(pdZPFit, 'k');
hold off; 
% 
% figure, plot(pnCalibrationIndex, pdAngle); 
% hold on; plot(pdK, pdAngle); 
% hold off; 
% 
% figure, plot(pnCalibrationIndex, pdK); 
% hold on; plot(pnZPIndex, pdCalibrationZPPoint); hold off; 
% 
% figure, plot(pnCalibrationIndex, pdIMAQMasked); 
% hold on; plot(pdK, pdIMAQMasked); 