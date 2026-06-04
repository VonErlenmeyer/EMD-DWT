%% QRS peak detection

qrsInput = finalSignal;

% Optional: use absolute value if some QRS peaks are inverted
% qrsInput = abs(finalSignal);

minPeakDistance = round(0.25*fs);   % minimum 250 ms between QRS peaks
threshold = 0.40*max(qrsInput);     % adaptive threshold

[qrsPeaks, qrsLocs] = findpeaks(qrsInput, ...
    'MinPeakHeight', threshold, ...
    'MinPeakDistance', minPeakDistance);

figure;
plot(samples(idx), finalSignal(idx));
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