clearvars; 
close all; 

%% parameters

% figure display parameters
scrsz = get(groot,'ScreenSize');
nY = 2;
nBottom = 50;
nTop = 90;
nX = 3;
nLeft = 10;
nRight = 10;
nHeight = scrsz(4)-nBottom;
nWidth = scrsz(3)-nLeft;
fA = figure('Position',[nLeft+0*nWidth/nX nBottom+nHeight/2 nWidth/nX-nRight nHeight/nY-nTop]);
% fB = figure('Position',[nLeft+1*nWidth/nX nBottom+nHeight/2 nWidth/nX-nRight nHeight/nY-nTop]);
% fC = figure('Position',[nLeft+2*nWidth/nX nBottom+nHeight/2 nWidth/nX-nRight nHeight/nY-nTop]); 
fD = figure('Position',[nLeft+0*nWidth/nX nBottom+0*nHeight/2 nWidth/nX-nRight nHeight/nY-nTop]);
fE = figure('Position',[nLeft+1*nWidth/nX nBottom+0*nHeight/2 nWidth/nX-nRight nHeight/nY-nTop]);
% fF = figure('Position',[nLeft+2*nWidth/nX nBottom+0*nHeight/2 nWidth/nX-nRight nHeight/nY-nTop]);
clear scrsz nY nBottom nTop nX nLeft nRight nHeight nWidth;

% controling parameters
bMATLABInterp = true; 
bRef = 0;                % reference file: 1; no reference file: 0 
pnNumbers = 1:200; %1 : 512; % round(512 * (1.333 - (-2.000)) / 4.000); 
% nPos = pnNumbers(1); 

% processing parameters
dSurfThreshold = 45; 
nZPPaddingFactor = 2;


%% directories 
% data directories 
strFolder = 'volCochlea\'; 
strDir = ['D:\Raw data\Loma Linda 3D printed probe\20250806 Preliminary gerbil ear imaging img03\', strFolder, '\']; 
strSaveMat = ['D:\Processed data\Loma Linda 3D printed probe\20250806 Preliminary gerbil ear imaging img03\', strFolder, '\'];
strSaveFig = ['D:\Processed data\Loma Linda 3D printed probe\20250806 Preliminary gerbil ear imaging img03\', strFolder, '\figures\'];
mkdir(strSaveMat); 
mkdir(strSaveFig); 

%% load and process common variables 
% load calibration and dispersion
strCalibration = 'D:\Codes\Loma Linda 3D printed probe\calibration_20230331_Calibration_Coverslip_190293.mat'; 
strDispersion = 'D:\Codes\Loma Linda 3D printed probe\dispersion_20250725_3DP_SensitivityRolloff_3_103760.mat'; 

listFolder = dir(sprintf('%s*.dat', strDir));

% load header from the first data file
strFile = fullfile(listFolder(1).folder, listFolder(1).name); 
cellArrays = readHeader(strFile); 


nNumberLines = cellArrays{2,3};
nLineLength = cellArrays{2,4};
% read calibration arrays
try
    load(strCalibration); 
    clear pdK nZPFactor; 
catch
    fp = fopen(strCalibration, 'r', 'l');
    pnCalibrationIndex = fread(fp, [1, nLineLength], 'int32');
    pdCalibrationZPPoint = fread(fp, [1, nLineLength*nZPPaddingFactor], 'double');
    fclose(fp);
end


% read dispersion arrays
try 
    load(strDispersion); 
    pdDispersion = pdDispersionReal - 1i*pdDispersionImag;
    clear pdDispersionReal pdDispersionImag;
catch
    try         
        fp = fopen(strDispersion, 'r', 'l');
        pdDispersionRealImag = fread(fp, [1, 2*nLineLength], 'double');
        fclose(fp);
        pdDispersionReal = pdDispersionRealImag(1:2:end);
        pdDispersionImag = pdDispersionRealImag(2:2:end);
        clear pdDispersionRealImag;
        pdDispersion = pdDispersionReal - 1i*pdDispersionImag;
        clear pdDispersionReal pdDispersionImag;
    catch
        disp('No dispersion file loaded!'); 
    end
end

% create spectrum mask
pdHann = hann(64); 
pdMask = ones(nLineLength, 1); 
pdMask(1:32) = pdHann(1:32);
pdMask(end-31 : end) = pdHann(33:end); 
clear nLineLength; 

%% reference

listFolder = dir(sprintf('%s*.dat', strDir)); 

% read reference spectrum / calculate reference spectrum
if bRef         
    disp('reading reference...');
    listRef = dir(sprintf('%s*_Ref_*.dat', strDir));
    strReference = sprintf('%s%s', strDir, listRef(2).name);
%     [pdIMAQ, ~] = readData(strReference, cellArrays); 
    [~, data] = readRawOni(strReference); % reading Raw data
    pdIMAQ = data.pdIMAQ; % taking IMAQ data
    pdIMAQ = double(pdIMAQ); % converting int16 data to double
        
    pdRef = mean(pdIMAQ, 2);

    % calculate noise level
    pdSpectrum = pdIMAQ - repmat(pdRef, [1, size(pdIMAQ, 2)]); 
    clear pdIMAQ; 

    nMidLength = size(pdSpectrum, 1) / 2 + 1;
    pdFFT = fft(pdSpectrum);
    pdZPFFT = zeros([nZPPaddingFactor*size(pdSpectrum, 1), size(pdSpectrum, 2)]);
    pdFFT(nMidLength, :) = 0.5 * pdFFT(nMidLength, :);
    pdZPFFT(1:nMidLength, :) = pdFFT(1:nMidLength, :);
    pdZPFFT(end-nMidLength+2:end, :) = pdFFT(end-nMidLength+2:end, :);
    pdZPSpectrum = real(ifft(pdZPFFT)) * nZPPaddingFactor;
    clear nMidLength pdFFT pdZPFFT; 

    pnIndex = 2 * (0 : size(pdSpectrum, 1)-1);
    pdInterpolated = interp1(pdCalibrationZPPoint, pdZPSpectrum, pnIndex);
    try
        pdCorrected = pdInterpolated .* repmat(pdDispersion', [1, size(pdInterpolated, 2)]);
    catch % if no dispersion
        pdCorrected = pdInterpolated; 
    end

    pcdRefDepthProfiles = fft(pdCorrected);
    clear pdSpectrum pdZPSpectrum pnIndex pdInterpolated pdCorrected;
    pcdRefDepthProfiles(size(pcdRefDepthProfiles, 1)/2:end, :) = [];

%     pdRefDepthProfiles = pdDepthProfiles; 
%         pdNoise = mean(abs(pcdRefDepthProfiles), 2);
    pdNoise = std(real(pcdRefDepthProfiles), 0, 2); 


    clear pcdRefDepthProfiles;

else 
    disp('calculating reference...');
    pdRef = -1;
    for nNumber = pnNumbers(1)+ 20 : -1 : pnNumbers(1)+2
        strFile = [listFolder(nNumber).folder, '\', listFolder(nNumber).name];
        disp(strFile); 

%         [pdIMAQ, ~] = readData(strFile, cellArrays);
        [~, data] = readRawOni(strFile); % reading Raw data
        pdIMAQ = data.pdIMAQ; % taking IMAQ data
        pdIMAQ = double(pdIMAQ); % converting int16 data to double
        clear strFile; 

        if pdRef == -1
            pdRef = mean(pdIMAQ, 2);
        else
            pdRef = 0.9*pdRef + 0.1*mean(pdIMAQ, 2);
        end 
        clear pdIMAQ;
        
    end
    clear nNumber; 

end



    
%% read actual data file
disp('processing data...');

pdEFdB = zeros(length(pnNumbers), nNumberLines); 

ii = 1; 
for nNumber = pnNumbers
    
    % read IMAQ
    strFile = fullfile(listFolder(nNumber).folder, listFolder(nNumber).name); 
    fprintf('%d/%d: %s \n', nNumber-pnNumbers(1)+1, length(pnNumbers), strFile);
%     [pdIMAQ, ~] = readData(strFile, cellArrays);
    [~, data] = readRawOni(strFile); % reading Raw data
    pdIMAQ = data.pdIMAQ; % taking IMAQ data
    pdIMAQ = double(pdIMAQ); % converting int16 data to double
    
    if ~bRef
        pdRef = 0.9*pdRef + 0.1*mean(pdIMAQ, 2);
    end
    
    % subtract reference spectrum
    pdSpectrum = pdIMAQ - repmat(pdRef, [1, size(pdIMAQ,2)]);
    pdMaskedSpectrum = pdSpectrum .* repmat(pdMask, [1, nNumberLines]); 
    pdCorrectedSpectrum = pdMaskedSpectrum;
    pdSpectrum = pdCorrectedSpectrum; 
    clear pdMaskedSpectrum pdCorrectedSpectrum; 

    clear pdIMAQ;
    % zero-pad
    nMidLength = size(pdSpectrum, 1) / 2 + 1;
    pdFFT = fft(pdSpectrum);
    pdZPFFT = zeros([nZPPaddingFactor*size(pdSpectrum, 1), size(pdSpectrum, 2)]);
    pdFFT(nMidLength, :) = 0.5 * pdFFT(nMidLength, :);
    pdZPFFT(1:nMidLength, :) = pdFFT(1:nMidLength, :);
    pdZPFFT(end-nMidLength+2:end, :) = pdFFT(end-nMidLength+2:end, :);
    pdZPSpectrum = real(ifft(pdZPFFT)) * nZPPaddingFactor;
    clear nMidLength pdFFT pdZPFFT;
    % interpolation
    pnIndex = 2 * (0 : size(pdSpectrum, 1)-1);
    pdInterpolated = interp1(pdCalibrationZPPoint, pdZPSpectrum, pnIndex);
    % apply dispersion compensation
    try
        pdCorrected = pdInterpolated .* repmat(pdDispersion', [1, size(pdInterpolated, 2)]);
    catch % if no dispersion
        pdCorrected = pdInterpolated; 
    end
    % do final FFT
    pdDepthProfiles = fft(pdCorrected); 
    clear pdSpectrum pdZPSpectrum pnIndex pdInterpolated pdCorrected;
    pdDepthProfiles(size(pdDepthProfiles, 1)/2:end, :) = [];

    % intensity image        
    pdI = abs(pdDepthProfiles) .^ 2; 
    pddB = 10* log10(pdI); 

%         pdSNR = pdI ./ (repmat(pdNoise.^2, [1, size(pdI, 2)])); 


    % process surface 
    pdIFilt = imfilter(pdI, ones([8, 16])/(8*16), 'replicate');
    nOffset = 50; 
    pddBCropped = pdIFilt(nOffset + 1 : end, :);

    pdMin = min(pddBCropped);
    pdMax = max(pddBCropped);
    pdThreshold = pdMin + 0.6 * (pdMax - pdMin);
%     pdThreshold(pdThreshold < 10^(67/10)) = 10^(67/10);
    pdThreshold = repmat(pdThreshold, [size(pddBCropped, 1), 1]);
     

    pnSurfaceRaw = zeros(1, size(pddBCropped, 2));
    [pnX, pnY] = find(pddBCropped > pdThreshold);
    pnSurfaceRaw(flipud(pnY)) = flipud(pnX);
    pnSurface = round(movmean(pnSurfaceRaw, 7))' + nOffset + 2;

    clear nOffset pddBCropped pdMin pdMax pdThreshold
    clear pnSurfaceRaw pnX pnY; 


    % shift image up based on surface
    pddBShift = 0 * pddB; 
    for nLine = 1 : size(pddB, 2)
        nSurf = pnSurface(nLine)-10; 
        pdLineShift = circshift(pddB(:, nLine), -nSurf);
        pddBShift(:, nLine) = pdLineShift; 
        
    end
    clear nSurf pdLineShift; 

    % create en face image 
%     pdEFdB(nNumber, :) = mean(pddBShift(1:10, :), 1);
    pdEFdB(ii, :) = mean(pddBShift(1:20, :), 1);



    clear pddBShift; 
    

    % display 

    [~, strName, ~] = fileparts(strFile); 
    figure(fA), imagesc(pddB, [40, 90]), colormap(gray); colorbar; 
    hold on; plot(pnSurface, 'y', 'LineWidth', 1); hold off; 
    title(strName, 'Interpreter','none'); 

    figure(fD); 
    imagesc(pdEFdB, [40, 75]); colormap(gray); colorbar; 
    pbaspect([1, 1, 1]); 
    title(strName, 'Interpreter','none'); 
   

    drawnow; 
    ii = ii + 1; 

end

figure(fD); 
imagesc(pdEFdB, [40, 75]); colormap(1-gray); colorbar; 
pbaspect([1, 1, 1]); 
title(strName, 'Interpreter','none'); 
saveas(gcf, sprintf('%sEnFace_Original_%s.png', strSaveMat, strName), 'png'); 

keyboard; 

nShift = 0; 
pdEFdBAdjusted = circshift(pdEFdB, [0, -nShift]); 
% pdEFdBAdjusted = flipud(pdEFdBAdjusted);        % fast scan axis: horizontal

% pdEFdBAdjusted = flipud(pdEFdBAdjusted');       % fast scan axis: vertical


figure(fE); 
imagesc(pdEFdBAdjusted, [40, 75]); colormap(1-gray); colorbar; 
pbaspect([1, 1, 1]); 
title(strName, 'Interpreter','none'); 
saveas(gcf, sprintf('%sEnFace_Adjusted_%s.png', strSaveMat, strName), 'png'); 
% 
save(sprintf('%sEnFace_%s.mat', strSaveMat, strName), 'pdEFdB', 'pdEFdBAdjusted'); 

pddBShifted = circshift(pddB, [0, -nShift]); 
figure, 
subplot(2, 5, 1:5); 
imagesc(pddBShifted(1:512, :), [40, 100]), colormap(1-gray); colorbar; 
hold on; plot(pnSurface, 'y', 'LineWidth', 2); hold off; 
pbaspect([4.04, 3.58/2, 1]); 
title(strName, 'Interpreter','none'); 

pdX = linspace(1, 2048, 7); 
for ii = 1 : numel(pdX) 
    hold on; plot([pdX(ii), pdX(ii)], [100,400], 'r');     
end
hold off; 

for ii = 1 : numel(pdX) - 2
    subplot(2, 5, ii+5); 
    nLineInd = round(pdX(ii+1)); 
    pdDepthProfile = mean(pddBShifted(:, nLineInd-10:nLineInd+10), 2); 
    [dPk, nInd] = max(pdDepthProfile(101:400));
    pdPeak(ii) = dPk - 43.8; 


    plot(pdDepthProfile); 
    xlim([100, 400]); ylim([20, 100]); 
    hold on; plot(nInd+100, dPk, 'r*'); hold off; 
    grid on; 
    camroll(-90);     

end

figure, 
pdScanVolt = linspace(-2, 2, 7); 
plot(pdScanVolt(2:end-1), pdPeak, 'o--', 'LineWidth', 2); 
xlim([-2, 2]); ylim([15, 60]); 
grid on; 
xlabel('Scan voltage, V'); ylabel('SNR, dB'); 



%% FUNCTION: read header
function cellArrays = readHeader(strFile)

fp = fopen(strFile, 'r', 'n', 'US-ASCII');
% read filename
nLength = fread(fp, 1, 'int');  strTest = transpose(char(fread(fp, nLength+1, 'char')));  strTest(1) = [];
strFilename = strTest;
clear nLength strTest;
% read frame number
nLength = fread(fp, 1, 'int');  strTest = transpose(char(fread(fp, nLength+1, 'char')));  strTest(1) = [];  eval(strTest);
clear nLength strTest;
% read number of data arrays

nLength = fread(fp, 1, 'int');  strTest = transpose(char(fread(fp, nLength+1, 'char')));  strTest(1) = [];  eval(strTest);
clear nLength strTest;
cellArrays{nNumberDataArrays+1, 5} = 0;
cellArrays{1,1} = strFilename;
cellArrays{1,2} = nFrameNumber;
clear strFilename nFrameNumber;
for nArrayNumber = 1 : nNumberDataArrays
    % read variable name, offset, number of lines, number of points, data type
    nLength = fread(fp, 1, 'int');  strTest = transpose(char(fread(fp, nLength+1, 'char')));  strTest(1) = [];  eval(strTest);  clear nLength strTest;
    nLength = fread(fp, 1, 'int');  strTest = transpose(char(fread(fp, nLength+1, 'char')));  strTest(1) = [];  eval(strTest);  clear nLength strTest;
    nLength = fread(fp, 1, 'int');  strTest = transpose(char(fread(fp, nLength+1, 'char')));  strTest(1) = [];  eval(strTest);  clear nLength strTest;
    nLength = fread(fp, 1, 'int');  strTest = transpose(char(fread(fp, nLength+1, 'char')));  strTest(1) = [];  eval(strTest);  clear nLength strTest;
    nLength = fread(fp, 1, 'int');  strTest = transpose(char(fread(fp, nLength+1, 'char')));  strTest(1) = [];  eval(strTest);  clear nLength strTest;
    cellArrays{nArrayNumber+1, 1} = strVar;
    cellArrays{nArrayNumber+1, 2} = nOffset;
    cellArrays{nArrayNumber+1, 3} = nNumberLines;
    cellArrays{nArrayNumber+1, 4} = nNumberPoints;
    cellArrays{nArrayNumber+1, 5} = strDataType;
    clear strVar nOffset nNumberLines nNumberPoints strDataType;
end % for nArrayNumber
clear nArrayNumber nNumberDataArrays;
fclose(fp);
clear fp ans; 

end