close all;  clearvars;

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
fB = figure('Position',[nLeft+1*nWidth/nX nBottom+nHeight/2 nWidth/nX-nRight nHeight/nY-nTop]);
fC = figure('Position',[nLeft+2*nWidth/nX nBottom+nHeight/2 nWidth/nX-nRight nHeight/nY-nTop]); 
fD = figure('Position',[nLeft+0*nWidth/nX nBottom+0*nHeight/2 nWidth/nX-nRight nHeight/nY-nTop]);
fE = figure('Position',[nLeft+1*nWidth/nX nBottom+0*nHeight/2 nWidth/nX-nRight nHeight/nY-nTop]);
% fF = figure('Position',[nLeft+2*nWidth/nX nBottom+0*nHeight/2 nWidth/nX-nRight nHeight/nY-nTop]);
clear scrsz nY nBottom nTop nX nLeft nRight nHeight nWidth;

str = 'Sample Rolloff 1\';
strDir = ['E:\OCTdata\3DPrinted_OCT\img01\', str];
% strSave = ['E:\Processed data\1310 Loma Linda test\20230406 Loma Linda probe comparison with Thorlabs\', str];
% mkdir(strSave);

listFolder = dir(fullfile(strDir, '*.dat'));
listRef = dir(fullfile(strDir, '*Ref*.dat')); 

strReferenceFile = listRef(3).name;
% strCalibration = 'F:\Raw data\1310 Loma Linda test\20230331 Loma Linda probe test with Thorlabs base unit\calibration and dispersion\20230331_calibration.dat'; 
% strDispersion  = 'F:\Raw data\1310 Loma Linda test\20230331 Loma Linda probe test with Thorlabs base unit\calibration and dispersion\20201204_USC_dispersion.dat'; 
strCalibration = 'C:\Users\OCTuser\Desktop\UCR\MATLAB 3D printed probe\calibration_20230331_Calibration_Coverslip_190293.mat'; 
strDispersion = 'C:\Users\OCTuser\Desktop\UCR\MATLAB 3D printed probe\dispersion_20250725_3DP_SensitivityRolloff_3_103760.mat'; 


% processing data parameters
nZPPaddingFactor = 2;

% controling parameters
bRef = 1;                % reference file: 1; no reference file: 0 
pnNumbers = 6; % 1 : 1;
pnSet = 1 : 20; 



%% read header of data file, apply calibration and dispersion 
strFile = fullfile(listFolder(1).folder, listFolder(1).name); 
cellArrays = readHeader(strFile); 

% extract parameters from header before reading calibration and dispersion files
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
    fp = fopen(strDispersion, 'r', 'l');
    pdDispersionRealImag = fread(fp, [1, 2*nLineLength], 'double');
    fclose(fp);
    pdDispersionReal = pdDispersionRealImag(1:2:end);
    pdDispersionImag = pdDispersionRealImag(2:2:end);
    clear pdDispersionRealImag;
    pdDispersion = pdDispersionReal - 1i*pdDispersionImag;
    clear pdDispersionReal pdDispersionImag;
end


% create spectrum mask
pdHann = hann(64); 
pdMask = ones(nLineLength, 1); 
pdMask(1:32) = pdHann(1:32);
pdMask(end-31 : end) = pdHann(33:end); 
clear nLineLength; 

for nSet = pnSet 
    listFolder = dir(sprintf('%s*_%d_*.dat', strDir, nSet)); 

    %% read reference spectrum / calculate reference spectrum
%     if bRef
    
        listRef = dir(sprintf('%s*%d_Ref*.dat', strDir, nSet));
        strReference = sprintf('%s%s', strDir, listRef(3).name);
%         [pdIMAQ, ~] = readDataFile(strFile, cellArrays); 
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

        pnIndex = nZPPaddingFactor * (0 : size(pdSpectrum, 1)-1);
        pdInterpolated = interp1(pdCalibrationZPPoint, pdZPSpectrum, pnIndex);
        pdInterpolated(isnan(pdInterpolated)) = 0; 
        try
            pdCorrected = pdInterpolated .* repmat(pdDispersion', [1, size(pdInterpolated, 2)]);
        catch % if no dispersion
            pdCorrected = pdInterpolated; 
        end

        pcdRefDepthProfiles = fft(pdCorrected);
        clear pdSpectrum pdZPSpectrum pnIndex pdInterpolated pdCorrected;
        pcdRefDepthProfiles(size(pcdRefDepthProfiles, 1)/2+1:end, :) = [];

    %     pdRefDepthProfiles = pdDepthProfiles; 
%         pdNoise = mean(abs(pcdRefDepthProfiles), 2);
        pdNoise = std(real(pcdRefDepthProfiles), 0, 2); 

        clear pdDepthProfiles;

%     else 

    if ~bRef
        disp('calculating reference...');
        pdRef = -1;
        for nNumber = pnNumbers(1)+11 : -1 : pnNumbers(1)+2
            strFile = [listFolder(nNumber).folder, '\', listFolder(nNumber).name];
            disp(strFile); 

%             [pdIMAQ, ~] = readDataFile(strFile, cellArrays); 
            [~, data] = readRawOni(strFile); % reading Raw data

            pdIMAQ = data.pdIMAQ; % taking IMAQ data
            pdIMAQ = double(pdIMAQ); % converting int16 data to double
            clear data; 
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

    for nNumber = pnNumbers
        strFile = [listFolder(nNumber).folder, '\', listFolder(nNumber).name];
        disp(strFile);
%         [pdIMAQ, ~] = readDataFile(strFile, cellArrays); 
        [~, data] = readRawOni(strFile); % reading Raw data

        pdIMAQ = data.pdIMAQ; % taking IMAQ data
        pdIMAQ = double(pdIMAQ); % converting int16 data to double
        
        %% processing: intensity
        % extract and update reference spectrum
        if bRef == 0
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
        pnIndex = nZPPaddingFactor * (0 : size(pdSpectrum, 1)-1);
        pdInterpolated = interp1(pdCalibrationZPPoint, pdZPSpectrum, pnIndex);
        pdInterpolated(isnan(pdInterpolated)) = 0; 
        % apply dispersion compensation
        try
            pdCorrected = pdInterpolated .* repmat(pdDispersion', [1, size(pdInterpolated, 2)]);
        catch % if no dispersion
            pdCorrected = pdInterpolated; 
        end
        % do final FFT
        pdDepthProfiles = fft(pdCorrected); 
        clear pdSpectrum pdZPSpectrum pnIndex pdInterpolated pdCorrected;
        pdDepthProfiles(size(pdDepthProfiles, 1)/2+1:end, :) = [];
        
        pdDepthProfiles(729:734, :) = 0; 

        pdI = abs(pdDepthProfiles) .^ 2; 
        pddB = 10*log10(pdI);

        % SNR
        pdSNR = pdI ./ (repmat(pdNoise.^2, [1, size(pdI, 2)])); 

        % display 
        [~, strName, ~] = fileparts(strFile); 
        figure(fA), imagesc(pddB, [40, 100]), colormap(1-gray); colorbar; 
        title(strName, 'Interpreter','none'); 


        pddBProfile = mean(pddB, 2); 
        pdSNRProfile = 10*log10(mean(pdSNR, 2)); 

        pddBSet(:, nSet) = pddBProfile; 
        pdSNRSet(:, nSet) = pdSNRProfile; 


        figure(fB), subplot(2, 1, 1); 
        p1 = plot(pddBProfile); 
        hold on; p2 = plot(10*log10(pdNoise.^2)); hold off;         
        grid on; xlim([1, 1024]); ylim([35, 110]); 
        legend([p1 p2], {'data', 'reference noise, std(real(pdComplex))'});
        xlabel('depth, px'); ylabel('intensity, dB');
        title('Depth profiles')
        subplot(2, 1, 2); 
        hold on; p3 = plot(pdSNRProfile); 
        grid on; xlim([1, 1024]); ylim([0, 60]);
        xlabel('depth, px'); ylabel('SNR, dB');
        title('SNR, (|E|/|n|)^2'); 

        figure(fC); 
        hold on; p3 = plot(pdSNRProfile); 
        grid on; xlim([1, 1024]); ylim([0, 60]);
        xlabel('depth, px'); ylabel('SNR, dB');
        title('SNR, (|E|/|n|)^2'); 

        if nSet == 4
            [~, strName, ~] = fileparts(strFile); 
            figure(fD), imagesc(pddB, [40, 100]), colormap(1-gray); colorbar; 
            title(strName, 'Interpreter','none'); 

            figure(fE), subplot(2, 1, 1); 
            p1 = plot(pddBProfile); 
            hold on; p2 = plot(10*log10(pdNoise.^2)); hold off;         
            grid on; xlim([1, 1024]); ylim([35, 100]); 
            legend([p1 p2], {'data', 'reference noise, std(real(pdComplex))'});
            xlabel('depth, px'); ylabel('intensity, dB');
            title('Depth profiles')
            subplot(2, 1, 2); 
            p3 = plot(pdSNRProfile); 
            grid on; xlim([1, 1024]); ylim([0, 50]);
            xlabel('depth, px'); ylabel('SNR, dB');
            title('SNR, (|E|/|n|)^2'); 
        end 

        drawnow; 
%         keyboard;


    end
end

% clear dMuThreshold dPixelDepth nNumber pnNumbers;
% clear cellArrays nLPP nZPPaddingFactor;
% clear pdCalibrationZPPoint pdDispersion pnCalibrationIndex;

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

%% FUNCTION: read data file
function [pdIMAQ, pdDAQ] = readDataFile(strFile, cellArrays)

fp = fopen(strFile, 'r', 'l');
for nArrayNumber = 2 : size(cellArrays, 1)
    strVar        = cellArrays{nArrayNumber, 1};
    nOffset       = cellArrays{nArrayNumber, 2};
    nNumberLines  = cellArrays{nArrayNumber, 3};
    nNumberPoints = cellArrays{nArrayNumber, 4};
    strDataType   = cellArrays{nArrayNumber, 5};
    fseek(fp, nOffset, 'bof');
    strTest = sprintf('%s = fread(fp, [%d, %d], ''%s'');', strVar, nNumberPoints, nNumberLines, strDataType);
    eval(strTest);
    clear strVar nOffset nNumberLines nNumberPoints strDataType;
    clear strTest;
end
fclose(fp);
clear ans fp nArrayNumber;

end

