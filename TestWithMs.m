clear

[signal, fs, tm] = rdsamp('113', [], 5000);

channelOne = signal(:,1);
channelTwo = signal(:,2);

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
ThPlusD = s1*sqrt(2*log(m1));
ThPlusDD = s1*sqrt(2*log(m1));

ThMinusD = s2*sqrt(2*log(m2));
ThMinusDD = s2*sqrt(2*log(m2));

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
















