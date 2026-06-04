clear
close all

records = {'100','101','102','103','104','105','106','107','108','109',...
           '111','112','113','114','115','116','117','118','119',...
           '121','122','123','124','200','201','202','203','205',...
           '207','208','209','210','212','213','214'};

results = zeros(length(records), 9);

for r = 1:length(records)

    close all

    record = records{r};

    fprintf('\n==============================\n');
    fprintf('Processing record %s\n', record);
    fprintf('==============================\n');

    [signal, fs, tm] = rdsamp(record);

    channelOne = signal(:,1);
    channelTwo = signal(:,2);

    nSamples = size(channelOne,1);
    samples = 0:nSamples-1;

    %% Add baseline wander (BW)

    BW_freq = 0.3;
    BW_amplitude = 0.5;
    t = (0:nSamples-1)/fs;

    bwSignal = BW_amplitude * sin(2*pi*BW_freq*t)';

    channelOneNoisyBW = channelOne + bwSignal;

    figure;
    plot(samples(1:1000), channelOneNoisyBW(1:1000));
    title(['Noisy ECG with Baseline Wander - Record ', record]);
    xlabel('Samples');
    ylabel('Amplitude');

    %%

    Nplot = 1000;
    idx = 1:Nplot;

    figure;
    plot(samples(idx), channelOne(idx), samples(idx), channelOneNoisyBW(idx))
    title(['Original and Noisy ECG Signal - Record ', record]);
    xlabel('Samples');
    ylabel('Amplitude');
    legend('Original ECG', 'Noisy ECG');
    xlim([0 1000]);

    [imf, residual, info] = emd(channelOneNoisyBW, MaxNumIMF=3);

    figure;
    subplot(3,1,1);
    plot(samples(idx), imf(idx,1));
    title(['First IMF - Record ', record]);
    xlabel('Samples');
    ylabel('Amplitude');

    subplot(3,1,2);
    plot(samples(idx), imf(idx,2));
    title(['Second IMF - Record ', record]);
    xlabel('Samples');
    ylabel('Amplitude');

    reconSignal = imf(:,1) + imf(:,2) + imf(:,3);

    subplot(3,1,3);
    plot(samples(idx), reconSignal(idx), samples(idx), channelOneNoisyBW(idx));
    title(['IMFs Sum - Record ', record]);
    xlabel('Samples');
    ylabel('Amplitude');
    legend('Reconstructed from IMFs', 'Noisy ECG');

    % Apply DWT to reconstructed signal

    [cA, cD] = dwt(reconSignal, "sym8");

    % Apply DWT to first approximation

    [cAA, cDD] = dwt(cA, "sym8");

    % Calculate thresholds

    peak1 = max(cD);
    peak2 = max(cDD);

    vale1 = min(cD);
    vale2 = min(cDD);

    m1 = 0.25*(peak1 + peak2);
    m2 = 0.25*(vale1 + vale2);

    s1 = m1/0.6745;
    s2 = m2/0.6745;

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

    preFinal = idwt(cAA, cDD, "sym8", length(cA));
    finalSignal = idwt(preFinal, cD, "sym8", nSamples);

    figure;
    plot(samples(idx), finalSignal(idx));
    title(['Filtered Signal using Proposed Method - Record ', record]);
    xlabel('Samples');
    ylabel('Amplitude');
    xlim([0 1000]);

    %% QRS peak detection

    qrsInput = finalSignal;

    minPeakDistance = round(0.25*fs);
    threshold = 0.40*max(qrsInput);

    [qrsPeaks, qrsLocs] = findpeaks(qrsInput, ...
        'MinPeakHeight', threshold, ...
        'MinPeakDistance', minPeakDistance);

    figure;
    plot(samples(idx), finalSignal(idx));
    hold on;

    plotIdx = qrsLocs <= Nplot;
    plot(samples(qrsLocs(plotIdx)), qrsPeaks(plotIdx), 'o');

    title(['QRS Detection on Filtered Signal - Record ', record]);
    xlabel('Samples');
    ylabel('Amplitude');
    legend('Filtered Signal', 'Detected QRS Peaks');
    xlim([0 1000]);
    hold off;

    %% Performance metrics

    [ann, anntype] = rdann(record, 'atr');

    ann = ann(ann <= nSamples);

    tolerance = round(0.10*fs);

    TP = 0;
    FP = 0;
    FN = 0;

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

    fprintf('Record = %s\n', record);
    fprintf('TP = %d\n', TP);
    fprintf('FP = %d\n', FP);
    fprintf('FN = %d\n', FN);
    fprintf('TN = %d\n', TN);

    fprintf('Accuracy = %.4f %%\n', Accuracy);
    fprintf('Sensitivity = %.4f %%\n', Se);
    fprintf('PPV = %.4f %%\n', PPV);
    fprintf('DER = %.4f %%\n', DER);

    results(r,1) = str2double(record);
    results(r,2) = TP;
    results(r,3) = FP;
    results(r,4) = FN;
    results(r,5) = TN;
    results(r,6) = Accuracy;
    results(r,7) = Se;
    results(r,8) = PPV;
    results(r,9) = DER;

end

fprintf('\n==============================\n');
fprintf('FINAL AVERAGE RESULTS\n');
fprintf('==============================\n');

meanAccuracy = mean(results(:,6));
meanSe = mean(results(:,7));
meanPPV = mean(results(:,8));
meanDER = mean(results(:,9));

fprintf('Mean Accuracy = %.4f %%\n', meanAccuracy);
fprintf('Mean Sensitivity = %.4f %%\n', meanSe);
fprintf('Mean PPV = %.4f %%\n', meanPPV);
fprintf('Mean DER = %.4f %%\n', meanDER);

resultsTable = array2table(results, ...
    'VariableNames', {'Record','TP','FP','FN','TN','Accuracy','Sensitivity','PPV','DER'});

disp(resultsTable);