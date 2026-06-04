%% List of MIT-BIH record numbers to process
records = {'100','101','102','103','104','105','106','107','108','109','111','112','113','114','115','116','117','118','119','121','122','123','124','200','201','202','203','205','207','208','209','210','212','213','214'};

%% Loop over all records
for r = 1:length(records)
    
    rec = records{r};
    fprintf('\nProcessing record %s\n', rec);
    
    % Load the ECG signal
    [signal, fs, tm] = rdsamp(rec);  % full record
    channelOne = signal(:,1);
    channelTwo = signal(:,2);
    nSamples = size(channelOne,1);
    samples = 0:nSamples-1;
    
    % Add AWGN
    rng(1) % for reproducibility
    channelOneNoisy = channelOne + 0.3*randn(nSamples,1);
    
    % Optional: add PLI and BW as previously discussed
    % Example: 60Hz PLI
    pliFreq = 60;
    pliAmplitude = 0.05;
    t = (0:nSamples-1)/fs;
    %channelOneNoisy = channelOneNoisy + pliAmplitude*sin(2*pi*pliFreq*t)';
    
    % Baseline Wander (BW)
    bwFreq = 0.5;
    bwAmplitude = 0.1;
    %channelOneNoisy = channelOneNoisy + bwAmplitude*sin(2*pi*bwFreq*t)';
    
    % EMD decomposition
    [imf, residual, info] = emd(channelOneNoisy);
    reconSignal = imf(:,2) + imf(:,3) + imf(:,4);
    
    % DWT + thresholding (same as your code)
    [cA, cD] = dwt(reconSignal, "sym8");
    [cAA, cDD] = dwt(cA, "sym8");
    
    peak1 = max(cD); peak2 = max(cDD);
    vale1 = min(cD); vale2 = min(cDD);
    m1 = 0.25*(peak1 + peak2); m2 = 0.25*(vale1 + vale2);
    s1 = m1/0.6745; s2 = m2/0.6745;
    ThPlusD = s1*sqrt(2*log(length(cD)));
    ThPlusDD = s1*sqrt(2*log(length(cDD)));
    ThMinusD = s2*sqrt(2*log(length(cD)));
    ThMinusDD = s2*sqrt(2*log(length(cDD)));
    
    for index = 1:length(cD)
        if cD(index) > ThPlusD
            cD(index) = cD(index) - ThPlusD;
        elseif cD(index) < ThMinusD
            cD(index) = cD(index) + ThMinusD;
        else
            cD(index) = 0;
        end
    end
    for index = 1:length(cDD)
        if cDD(index) > ThPlusDD
            cDD(index) = cDD(index) - ThPlusDD;
        elseif cDD(index) < ThMinusDD
            cDD(index) = cDD(index) + ThMinusDD;
        else
            cDD(index) = 0;
        end
    end
    
    preFinal = idwt(cAA, cDD, "bior5.5", length(cA));
    finalSignal = idwt(preFinal, cD, "bior5.5", nSamples);
    
    %% QRS detection
    qrsInput = finalSignal;
    minPeakDistance = round(0.25*fs);
    threshold = 0.40*max(qrsInput);
    [qrsPeaks, qrsLocs] = findpeaks(qrsInput, ...
        'MinPeakHeight', threshold, ...
        'MinPeakDistance', minPeakDistance);
    
    %% Performance metrics
    [ann, anntype] = rdann(rec, 'atr');
    ann = ann(ann <= nSamples);
    tolerance = round(0.10*fs);
    
    TP = 0; FP = 0; FN = 0;
    matchedTruth = false(size(ann));
    for i = 1:length(qrsLocs)
        distances = abs(ann - qrsLocs(i));
        [minDistance, closestIndex] = min(distances);
        if minDistance <= tolerance && ~matchedTruth(closestIndex)
            TP = TP + 1;
            matchedTruth(closestIndex) = true;
        else
            FP = FP + 1;
        end
    end
    FN = sum(~matchedTruth);
    TN = nSamples - TP - FP - FN;
    
    Accuracy = (TP + TN)/(TP + TN + FP + FN) * 100;
    Se = TP/(TP + FN) * 100;
    PPV = TP/(TP + FP) * 100;
    DER = (FP + FN)/length(ann) * 100;
    
    fprintf('Record %s: TP=%d FP=%d FN=%d TN=%d\n', rec, TP, FP, FN, TN);
    fprintf('Accuracy=%.4f%% Sensitivity=%.4f%% PPV=%.4f%% DER=%.4f%%\n', Accuracy, Se, PPV, DER);
    
end
