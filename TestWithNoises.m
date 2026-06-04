clear

[signal, fs, tm] = rdsamp('113', [], 650000);

rng(1);
channelOne = signal(:,1);
channelTwo = signal(:,2);subplot(2,1,1)

nSamples = size(channelOne,1);
t = 0:fs:fs*nSamples-fs;

channelOneNoisy = channelOne + 0.3*randn(nSamples,1);
channelTwoNoisy = channelTwo + 0.3*randn(nSamples,1);

plot(t(1:2500), channelOne(1:2500), t(1:2500), channelOneNoisy(1:2500))

[imf, residual, info] = emd(channelOneNoisy, MaxNumIMF=3);

% Plot the first intrinsic mode function (IMF) and the residual
figure;
subplot(3,1,1);
plot(tm(1:2500), imf(1:2500,1));
title('First IMF');
xlabel('Time (s)');
ylabel('Amplitude');

subplot(3,1,2);
plot(tm(1:2500), imf(1:2500,2));
title('Second IMF');
xlabel('Time (s)');
ylabel('Amplitude');

reconSignal = imf(:,1) + imf(:,2) + imf(:,3);

subplot(3,1,3);
plot(tm(1:2500), reconSignal(1:2500), tm(1:2500), channelOneNoisy(1:2500));
title('IMFs Sum');
xlabel('Time (s)');
ylabel('Amplitude');

% Apply DWT to reconstructed signal
[cA, cD] = dwt(reconSignal, "sym8");

%Apply DWT to first approximation
[cAA, cDD] = dwt(cA, "sym8");

%Calculate thresholds
peak1 = max(cD);
peak2 = max(cDD);

vale1 = min(cD);
vale2 = min(cDD);

m1 = 0.25*(peak1 + peak2);
m2 = 0.25*(vale1 + vale2);

s1 = m1/0.6745;
s2 = m2/0.6745;

%Mj in the paper has to do with length (see Donoho & Johnstone)
ThPlusD = s1*sqrt(2*log(length(cD)));
ThPlusDD = s1*sqrt(2*log(length(cDD)));

ThMinusD = s2*sqrt(2*log(length(cD)));
ThMinusDD = s2*sqrt(2*log(length(cDD)));

for index = 1:length(cD)
    if cD(index,1) > ThPlusD
        cD(index,1) = cD(index,1) - ThPlusD;
    elseif cD(index,1) < ThMinusD
        cD(index,1) = cD(index,1) + ThMinusD;
    else
        cD(index,1) = 0;
    end
end

for index = 1:length(cDD)
    if cDD(index,1) > ThPlusDD
        cDD(index,1) = cDD(index,1) - ThPlusDD;
    elseif cDD(index,1) < ThMinusDD
        cDD(index,1) = cDD(index,1) + ThMinusDD;
    else
        cDD(index,1) = 0;
    end
end

preFinalOne = idwt(cAA, cDD, "sym8", length(cA));
finalSignalOne = idwt(preFinalOne, cD, "sym8");

figure;
plot(tm(1:1000), finalSignalOne(1:1000));
title('Final Signal (Normal)');
xlabel('Time (s)');
ylabel('Amplitude');

%% QRS peak detection

qrsInput = finalSignalOne;

idx = 1:1000;
samples = 0:nSamples-1;
Nplot = 1000;

% Optional: use absolute value if some QRS peaks are inverted
% qrsInput = abs(finalSignal);

minPeakDistance = round(0.25*fs);   % minimum 250 ms between QRS peaks
threshold = 0.40*max(qrsInput);     % adaptive threshold

[qrsPeaks, qrsLocs] = findpeaks(qrsInput, ...
    'MinPeakHeight', threshold, ...
    'MinPeakDistance', minPeakDistance);

figure;
plot(samples(idx), finalSignalOne(idx));
hold on;

% keep only detected peaks inside first 1000 samples for plotting
plotIdx = qrsLocs <= Nplot;
plot(samples(qrsLocs(plotIdx)), qrsPeaks(plotIdx), 'o');

title('QRS Detection on Filtered Signal');
xlabel('Samples');
ylabel('Amplitude');
legend('Filtered Signal', 'Detected QRS Peaks');
xlim([0 1000]);
hold off;

%% Performance metrics

% Read reference annotations from MIT-BIH
%[ann, anntype] = rdann('100', 'atr', [], 5000);
[ann, anntype] = rdann('113', 'atr');

% Keep only annotations inside the analysed signal
ann = ann(ann <= nSamples);

% Tolerance window: detected peak can be slightly shifted
tolerance = round(0.10*fs);   % 100 ms tolerance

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

% TN is not very meaningful for peak detection, but needed for paper formula.
% We approximate TN as the remaining non-peak samples.
TN = nSamples - TP - FP - FN;

Accuracy = (TP + TN)/(TP + TN + FP + FN) * 100;
Se = TP/(TP + FN) * 100;
PPV = TP/(TP + FP) * 100;
DER = (FP + FN)/length(ann) * 100;

fprintf('TP = %d\n', TP);
fprintf('FP = %d\n', FP);
fprintf('FN = %d\n', FN);
fprintf('TN = %d\n', TN);

fprintf('Accuracy = %.4f %%\n', Accuracy);
fprintf('Sensitivity = %.4f %%\n', Se);
fprintf('PPV = %.4f %%\n', PPV);
fprintf('DER = %.4f %%\n', DER);
















