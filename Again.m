clear
close all;

[signal, fs, tm] = rdsamp('113', [], 650000);

channelOne = signal(:,1);
channelTwo = signal(:,2);

nSamples = size(channelOne,1);
t = 0:fs:fs*nSamples-fs;

channelOneNoisy = channelOne + 0.3*randn(nSamples,1);
channelTwoNoisy = channelTwo + 0.3*randn(nSamples,1);

f = fs*(0:nSamples/2)/nSamples;
fftOne = fft(channelOneNoisy);
plot(f, abs(fftOne(1:nSamples/2+1)), 'LineWidth', 2);
xlim([0 1]) % for example, show 0 to 1 Hz
grid on

[imf, residual, info] = emd(channelOneNoisy);

figure;
subplot(3,1,1);
plot(tm(1:1000), imf(1:1000,1));
title('First IMF');
xlabel('Time (s)');
ylabel('Amplitude');

subplot(3,1,2);
plot(tm(1:1000), imf(1:1000,2));
title('Second IMF');
xlabel('Time (s)');
ylabel('Amplitude');

subplot(3,1,3);
plot(tm(1:1000), imf(1:1000,3));
title('Third IMF');
xlabel('Time (s)');
ylabel('Amplitude');

figure;
subplot(3,1,1);
plot(tm(1:1000), imf(1:1000,4));
title('Fourth IMF');
xlabel('Time (s)');
ylabel('Amplitude');

subplot(3,1,2);
plot(tm(1:1000), imf(1:1000,5));
title('Fifth IMF');
xlabel('Time (s)');
ylabel('Amplitude');

subplot(3,1,3);
plot(tm(1:1000), imf(1:1000,6));
title('Sixth IMF');
xlabel('Time (s)');
ylabel('Amplitude');

figure;
subplot(3,1,1);
plot(tm(1:1000), imf(1:1000,7));
title('Seventh IMF');
xlabel('Time (s)');
ylabel('Amplitude');

subplot(3,1,2);
plot(tm(1:1000), imf(1:1000,8));
title('Eighth');
xlabel('Time (s)');
ylabel('Amplitude');

subplot(3,1,3);
plot(tm(1:1000), residual(1:1000));
title('Residual');
xlabel('Time (s)');
ylabel('Amplitude');

figure;
subplot(2,1,1);
plot(tm(1:1000), channelOneNoisy(1:1000));
title('Original');
xlabel('Time (s)');
ylabel('Amplitude');

emdOneRecon = imf(:,3) + imf(:,4) + imf(:,5);

subplot(2,1,2);
plot(tm(1:1000), emdOneRecon(1:1000));
title('Recon');
xlabel('Time (s)');
ylabel('Amplitude');

[cA1, cD1] = dwt(emdOneRecon, "sym8");
[cA2, cD2] = dwt(cA1, "sym8");
[cA3, cD3] = dwt(cA2, "sym8");
[cA4, cD4] = dwt(cA3, "sym8");
[cA5, cD5] = dwt(cA4, "sym8");

cDAll = {cD1, cD2, cD3, cD4, cD5};
cAAll = {cA1, cA2, cA3, cA4, cA5};

maxCD = zeros([5 1]);
minCD = zeros([5 1]);

ThPlus = zeros([5 1]);
ThMinus = zeros([5 1]);

for i=1:5
    maxCD(i) = max(cDAll{i});
    minCD(i) = min(cDAll{i});
end

s = [0.25*(sum(maxCD))/0.6745, 0.25*(sum(minCD))/0.6745];

for i=1:5
    ThPlus(i) = 0.25*(sum(maxCD))/4;
    ThMinus(i) = 0.25*(sum(minCD))/4;
end

for i=1:5
    for j = 1:length(cDAll{i})
        if cDAll{i}(j,1) > ThPlus(i)
            cDAll{i}(j,1) = cDAll{i}(j,1) - 2*ThPlus(i);           
        elseif cDAll{i}(j,1) < -ThMinus(i)
            cDAll{i}(j,1) = cDAll{i}(j,1) + 2*ThMinus(i);
        else
            cDAll{i}(j,1) = 0;
        end
    end
end

x = cAAll{5};

for i=5:-1:1
    x = idwt(x, cDAll{i}, "sym8", length(cAAll{i}));
end

dwtSigRec = x;

% Plot the reconstructed signal from DWT
figure;
plot(tm(1:1000), dwtSigRec(1:1000)/max(dwtSigRec(1:1000)));
title('Reconstructed Signal from DWT');
xlabel('Time (s)');
ylabel('Amplitude');