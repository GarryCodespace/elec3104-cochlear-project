N = 512;                 % Number of sections
x_delta = 3.5/N;         % Distance between sections (cm)
fs = 16000;              % Sampling frequency (Hz)
Qp = 14;                   % quality factor of the resonator
Qz = 16;              % quality factor of the notch filter  
% Frequencies at which to evaluate each filter
f = linspace(0, fs/2, 2049).';
% create array to store the membrane position and resonant frequency
% [0, 0, 0, ... , 0]
x_positions = zeros(1, N);
fp_values = zeros(1, N);
% create array to store displacement frequency response at every section
% [0, 0, 0, ... , 0]
fz_values = zeros(1,N);
% create

displacementDB = zeros(length(f), N);
inputDB = zeros(length(f), 1);
BWp_values = zeros(1,N);
BWz_values = zeros(1,N);
Gp_values = zeros(1,N);
Gz_values = zeros(1,N);
b1_values = zeros(1,N);
b2_values = zeros(1,N);
a1_values = zeros(1,N);
a2_values = zeros(1,N);
a1_prime_values = zeros(1,N);
a2_prime_values = zeros(1,N);
for i = 1:N
    % Calculate x for the current iteration
    x = (i-1)*x_delta;
    % Store the x position in the array(how far away from the mouthpiece)
    x_positions(i) = x;
    % Frequency
    fp = 7500*10^(-0.667*x);
    fp_values(i) = fp;
    BWp = fp/Qp;              % bandwidth of the resonator
    rp = 1 - pi*BWp/fs;          % pole radius of the resonator
    % assignment specifies that the notch filter should be at 0.985*fp of the previous section,
    % Notch frequency
    if i == 1
        fz = 7580;
    else
        fz = 0.985 * fp_values(i-1);
    end
    fz_values(i) = fz;
    % Notch bandwidth and radius calcuated from the quality factor of the notch filter
    BWz = fz/Qz;
    rz = 1 - pi*BWz/fs;
    % Notch angular frequency
    wz = 2*pi*fz/fs;
    % Normalized angular frequency
    w0 = 2*pi*fp/fs;
    % RESONATOR
    p1 = rp*exp(1j*w0);
    p2 = rp*exp(-1j*w0);
    a_res = real(poly([p1 p2]));
    Gp = sum(a_res);
    b_res = Gp;
    % NOTCH FILTER
    z1 = rz*exp(1j*wz);
    z2 = rz*exp(-1j*wz);
    % gain normalisation from step 3
    % Numerator coefficients
    b_raw = real(poly([z1 z2]));
    BWp_values(i) = BWp;
    BWz_values(i) = BWz;
    
    Gp_values(i) = Gp;
    
    b1_values(i) = -a_res(2);
    b2_values(i) = a_res(3);
    
    a1_values(i) = 2*cos(wz);
    a2_values(i) = 1;
    
    a1_prime_values(i) = -b_raw(2);
    a2_prime_values(i) = b_raw(3);
    % Lecturer's gain normalisation
    Gz = 1/sum(b_raw);
    Gz_values(i) = Gz;
    b_notch = Gz*b_raw;
    a_notch = 1;
    H_res = freqz(b_res, a_res, f, fs);
    H_notch = freqz(b_notch, a_notch, f, fs);
    % Calculate the magnitude in dB, avoiding log of zero
    resDB = 20*log10(max(abs(H_res), 1e-300));
    notchDB = 20*log10(max(abs(H_notch), 1e-300));
% record displacement response at the current section, 
% addition because the resonator its in logarithmic scale, so we add the dB values
    displacementDB(:,i) = inputDB + resDB;
% record the response arriving at the current section, addition because the notch filter its in logarithmic scale, so we add the dB values
    inputDB = displacementDB(:,i) + notchDB;
    % CASCADE and store the response of the current section
    sectionDB = resDB + notchDB;
    % Plot only the first iteration
    if i == 1
        first_resDB = resDB;
        first_notchDB = notchDB;
        first_sectionDB = sectionDB;
        fprintf('Resonator gain Gp = %.4f\n', Gp);
        fprintf('Notch gain Gz = %.4f\n', Gz);
        disp('Resonator coefficients:');
        disp(a_res);
        disp('Notch coefficients before gain:');
        disp(b_raw);
    end
end
    % step 1 result 
    %
    % STEP 1: Create table of all 512 filter frequencies
    Step1Table = table( ...
        (1:N)', ...
        x_positions', ...
        fp_values', ...
        fz_values', ...
        'VariableNames', ...
        {'Section','Position_cm','fp_Hz','fz_Hz'} ...
    );
    % Display selected sections
    disp(Step1Table([1 2 3 512],:));
    % Save results to CSV
    writetable(Step1Table,'Step1_Frequencies.csv');


    figure;
    subplot(3,1,1);
    plot(f, first_resDB);
    title('Resonator - Section 1');
    ylabel('Magnitude (dB)');
    ylim([-80 50]);
    grid on;

    subplot(3,1,2);
    plot(f, first_notchDB);
    title('Notch Filter - Section 1');
    ylabel('Magnitude (dB)');
    ylim([-80 50]);
    grid on;

    subplot(3,1,3);
    plot(f, first_sectionDB);
    title('Cascaded Filter - Section 1');
    xlabel('Frequency (Hz)');
    ylabel('Magnitude (dB)');
    ylim([-80 50]);
    grid on;
    
    figure;
    plot(f, inputDB);
    xlabel('Frequency (Hz)');
    ylabel('Magnitude (dB)');
    title('Response After All 512 Sections');
    grid on;
% we want to see the relative displacement of the membrane, 
% so we subtract the maximum value of each frequency from the entire column, 
% this way we can see how much each section contributes to the overall response
% this means that the maximum value of each frequency will be 0 dB, 
%  and the rest of the values will be negative,
%  indicating how much less they are than the maximum value
    relativeDB = displacementDB - max(displacementDB, [], 2);
    % how to plot the relative displacement of the membrane, we can use imagesc,
    % which will create a heatmap of the relative displacement of the membrane,
    % where the x-axis is the position along the membrane,
    % the y-axis is the frequency, and the color indicates the relative displacement in dB
    figure;
    imagesc(x_positions, f, max(relativeDB, -80));
    axis xy;
    ylim([0 7500]);
    xlabel('Distance Along Membrane (cm)');
    ylabel('Frequency (Hz)');
    title('Relative Membrane Displacement Response');
    colorbar;
    clim([-80 0]);
    hold on;
    plot(x_positions, fp_values, 'w--', 'LineWidth', 2);
    hold off;
    clim([-80 0]);

    Step2Table = table( ...
        (1:N)', ...
        fp_values', ...
        repmat(Qp,N,1), ...
        BWp_values', ...
        fz_values', ...
        repmat(Qz,N,1), ...
        BWz_values', ...
        'VariableNames', ...
        {'Section','fp_Hz','Qp','BWp_Hz','fz_Hz','Qz','BWz_Hz'} ...
    );
    
    disp(Step2Table([1 2 3 512],:));
    
    writetable(Step2Table,'Step2_Bandwidths.csv');
    ResultsTable = table( ...
    (1:N)', ...
    fp_values', fz_values', ...
    repmat(Qp,N,1), repmat(Qz,N,1), ...
    BWp_values', BWz_values', ...
    Gp_values', b1_values', b2_values', ...
    Gz_values', a1_values', a2_values', ...
    a1_prime_values', a2_prime_values', ...
    'VariableNames', { ...
    'Section','fp','fz','Qp','Qz', ...
    'BWp','BWz','Gp','b1','b2', ...
    'Gz','a1','a2','a1_prime','a2_prime'});
    
    disp(ResultsTable([1 2 3 512],:));
    
    writetable(ResultsTable,'Complete_Filter_Parameters.csv');

%Step 4: Time-Domain Simulation
    numSamples = 32768;
    n = (0:numSamples-1)';   % create number of sampling 

    % Create a unit impulse
    % \[x[n]=[1,0,0,0,0]
    
    impulse = zeros(numSamples,1);
    impulse(1) = 1;

    %create the sinusoid
    sinusoid = sin(2*pi*1000*n/fs);
    
    % create the matrix to store all outputs
    % For each input, record the displacement and pressure outputs in two separate matrices. Each matrix should have 512
    % columns, representing the sections, and one row per input sample.
    % create 4 tables

    impulseDisplacement = zeros(numSamples,N);
    impulsePressure = zeros(numSamples,N);

    sineDisplacement = zeros(numSamples,N);
    sinePressure = zeros(numSamples,N);

    % Impulse input 
    impulseInput = impulse;

    % sinusoidal input
    sineInput = sinusoid;
    for i = 1:N
        % resonator numrator 
        b_res = Gp_values(i);
        % resonator denominator
        a_res = [1, -b1_values(i), b2_values(i)];
        % notch filter numberator 
        b_notch = Gz_values(i) * [1, -a1_prime_values(i), a2_prime_values(i)];

        %Apply the filter function Y(z) = H(z)X(z) to the impulse input 
        % and store the output in the impulseDisplacement matrix
        impulseDisplacement(:,i) = filter(b_res,a_res,impulseInput);

        impulsePressure(:,i) = filter(b_notch,1,impulseDisplacement(:,i));

        % next section's input is the current section's output
        impulseInput = impulsePressure(:,i);

        sineDisplacement(:,i) = filter(b_res,a_res,sineInput);

        sineInput = filter(b_notch,1,sineDisplacement(:,i));
        
        sinePressure(:,i) = sineInput;
    end

%% Impulse displacement at the highest and lowest centre frequencies
% Run the simulation above first. Each column of impulseDisplacement stores
% one section's displacement, and each row represents one time sample.
% These responses include the preceding sections in the cochlear cascade.
% They show displacement before spatial differentiation.

% max returns both the largest frequency and its position in fp_values.
% That position identifies the matching column of impulseDisplacement.
% With the current settings, the highest frequency is 7500 Hz at section 1.
% [highestFrequency, highestSection] = max(fp_values);

% min similarly finds the lowest frequency, about 35.08 Hz at section 512.
% Finding the indices automatically keeps the selection tied to fp_values.
% [lowestFrequency, lowestSection] = min(fp_values);

% size(...,1) counts the time samples. Start at sample number zero because
% MATLAB row 1 contains the impulse applied at t = 0.
% Dividing by fs converts samples to seconds; multiplying by 1000 gives ms.
% The apostrophe turns the time vector into a column matching the data.
% impulseTimeMs = (0:size(impulseDisplacement,1)-1)' / fs * 1000;

% Open a named figure containing two vertically stacked plots.
% extremeImpulseFigure = figure('Name','Highest and lowest frequency impulse responses', ...
%     'Color','w');

% Select the upper plot: two rows, one column, first position.
% subplot(2,1,1);
% The colon selects all time samples at the highest-frequency section.
% plot(impulseTimeMs, impulseDisplacement(:,highestSection));
% Zoom into the first 5 ms to reveal this section's rapid, short ringing.
% xlim([0 5]);
% Label the physical meaning of the two axes.
% xlabel('Time (ms)');
% ylabel('Displacement');
% sprintf inserts the actual section number and frequency into the title.
% %d prints an integer and %.2f prints two digits after the decimal point.
% title(sprintf('Highest centre frequency: section %d, %.2f Hz', ...
%     highestSection, highestFrequency));
% Grid lines help compare oscillation periods and displacement values.
% grid on;

% Select the lower plot and extract all samples at the lowest-frequency section.
% subplot(2,1,2);
% plot(impulseTimeMs, impulseDisplacement(:,lowestSection));
% Use a longer 500 ms view because low-frequency oscillations are slower
% and this response includes the delay accumulated through the cascade.
% xlim([0 500]);
% xlabel('Time (ms)');
% ylabel('Displacement');
% title(sprintf('Lowest centre frequency: section %d, %.2f Hz', ...
%     lowestSection, lowestFrequency));
% grid on;

% Interpretation: compare oscillation speed, response delay and decay.
% Read each panel's time and amplitude scales before comparing the curves.
% The different x limits only change the displayed view of the stored data.

%% Spatial differentiation (page 17: unscaled adjacent-section differences)
% Rows are time samples; columns are positions along the membrane.
% Take differences across columns, keeping each time sample unchanged.
impulseFirstDiff = impulseDisplacement(:,1:end-1) - impulseDisplacement(:,2:end);
impulseSecondDiff = impulseFirstDiff(:,1:end-1) - impulseFirstDiff(:,2:end);

sineFirstDiff = sineDisplacement(:,1:end-1) - sineDisplacement(:,2:end);
sineSecondDiff = sineFirstDiff(:,1:end-1) - sineFirstDiff(:,2:end);

% Each stage removes one column: N -> N-1 -> N-2. No boundary padding. 
% because it is the difference between adjacent sections, the first difference will have N-1 columns, 
% and the second difference will have N-2 columns.
% Label each difference by its leftmost section, as in the handout.

firstDiffSections = 1:N-1;
secondDiffSections = 1:N-2;

% MATLAB row 1001 represents n=1000 because n starts at zero.
sampleRow = 1001;
figure;
subplot(3,1,1);
plot(1:N, sineDisplacement(sampleRow,:));
title(sprintf('1 kHz: before spatial differentiation, t = %.2f ms', n(sampleRow)/fs*1000));
ylabel('Displacement');
xlabel('Section number');
grid on;

subplot(3,1,2);
plot(firstDiffSections, sineFirstDiff(sampleRow,:));
title('After first spatial difference');
ylabel('First difference');
xlabel('Section number');
grid on;

subplot(3,1,3);
plot(secondDiffSections, sineSecondDiff(sampleRow,:));
title('After second spatial difference');
ylabel('Second difference');
xlabel('Section number');
grid on;

figure;

plot(n/fs,impulseDisplacement(:,88));
hold on;
plot(n/fs,impulseDisplacement(:,226));
plot(n/fs,impulseDisplacement(:,422));
hold off;

xlabel('Time (s)');
ylabel('Displacement');
title('Impulse Responses at Selected Sections');
legend('Section 88','Section 226','Section 422');
grid on;

figure;

plot(x_positions,sineDisplacement(1000,:));

xlabel('Distance Along Membrane (cm)');
ylabel('Displacement');
title('1 kHz Sinusoid - Membrane Displacement at Sample 1000');
grid on;



% CHECK 1: Verify matrix sizes
size(impulseDisplacement)
size(impulsePressure)
size(sineDisplacement)
size(sinePressure)

% CHECK 2: Verify stability and valid outputs
maxPoleRadius = max(sqrt(b2_values));
fprintf('Maximum pole radius: %.6f\n', maxPoleRadius);

fprintf('Impulse values finite: %d\n', ...
    all(isfinite(impulseDisplacement(:))));

fprintf('Sinusoid values finite: %d\n', ...
    all(isfinite(sineDisplacement(:))));

% CHECK 3: Compare FFT and freqz at section 192
section = 192;

Y = fft(impulseDisplacement(:,section));

[~,idx] = min(abs(f-1000));
k = round(1000*numSamples/fs) + 1;

fftDB = 20*log10(max(abs(Y(k)),1e-300));
freqzDB = displacementDB(idx,section);

fprintf('FFT at 1 kHz: %.4f dB\n',fftDB);
fprintf('freqz at 1 kHz: %.4f dB\n',freqzDB);

% CHECK 4: Check notch DC gain
notchDC = Gz_values(1) * ...
    (1-a1_prime_values(1)+a2_prime_values(1));

fprintf('Section 1 notch DC gain: %.4f\n',notchDC);

% CHECK 5: Find predicted strongest 1 kHz section
[~,peakSection] = max(displacementDB(idx,:));

fprintf('Predicted peak section: %d\n',peakSection);
fprintf('Resonant frequency: %.2f Hz\n',fp_values(peakSection));



%% Impulse comparison: same arrangement and sample ranges as page 18
impulseComparisonFigure = figure('Name','Impulse responses before and after spatial differentiation', ...
    'Color','w','Position',[100 100 1100 850]);
sections = [88 226 422];
sampleLimits = [300 1500 5000];

for k = 1:numel(sections)
    sectionNumber = sections(k);
    subplot(3,2,2*k-1);
    plot(n,impulseDisplacement(:,sectionNumber),'Color',[0.15 0.48 0.75],'LineWidth',1);
    xlim([0 sampleLimits(k)]);
    title(sprintf('Section %d (%.1f Hz)\nBefore spatial differentiation',sectionNumber,fp_values(sectionNumber)));
    xlabel('Sample number');
    ylabel('Displacement');
    grid on;
    set(gca,'Color','w','XColor','k','YColor','k');
    set(get(gca,'Title'),'Color','k');

    subplot(3,2,2*k);
    plot(n,impulseSecondDiff(:,sectionNumber),'Color',[0.15 0.48 0.75],'LineWidth',1);
    xlim([0 sampleLimits(k)]);
    title(sprintf('Section %d (%.1f Hz)\nAfter two spatial differences',sectionNumber,fp_values(sectionNumber)));
    xlabel('Sample number');
    ylabel('Second spatial difference');
    grid on;
    set(gca,'Color','w','XColor','k','YColor','k');
    set(get(gca,'Title'),'Color','k');
end
sgtitle('Displacement impulse responses: before and after spatial differentiation','Color','k');

%% FFT magnitude responses at section 192 (page 19)
fftSection = 192;
% Each column is an impulse response from the original model input.
sectionImpulseResponses = [impulseDisplacement(:,fftSection), ...
    impulseFirstDiff(:,fftSection), impulseSecondDiff(:,fftSection)];
fftLength = size(sectionImpulseResponses,1);
sectionFFT = fft(sectionImpulseResponses,fftLength,1); % Transform along time.
positiveBins = 1:(floor(fftLength/2)+1); % DC through Nyquist.
fftFrequencyHz = (positiveBins-1)'*fs/fftLength;
% A unit impulse has FFT = 1: do not divide by fftLength or double the bins.
% Retain absolute transfer magnitudes; do not normalise each curve to its peak.
sectionMagnitudeDB = 20*log10(max(abs(sectionFFT(positiveBins,:)),1e-12));
fftStageTitles = {'Before spatial differentiation', ...
    'After first spatial difference','After second spatial difference'};
fftComparisonFigure = figure('Name','Section 192 FFT comparison', ...
    'Color','w','Position',[100 100 1000 850]);
for fftStage = 1:3
    subplot(3,1,fftStage);
    plot(fftFrequencyHz,sectionMagnitudeDB(:,fftStage), ...
        'Color',[0.15 0.48 0.75],'LineWidth',1.5);
    xlim([0 2000]); % Zoom around this section's approximately 1 kHz tuning.
    ylim([-100 10]); % Identical limits make attenuation directly comparable.
    xlabel('Frequency (Hz)');
    ylabel('Magnitude (dB)');
    title(fftStageTitles{fftStage});
    grid on;
    set(gca,'Color','w','XColor','k','YColor','k');
    set(get(gca,'Title'),'Color','k');
end
sgtitle(sprintf('Section %d (local resonator %.1f Hz): impulse-response FFTs', ...
    fftSection,fp_values(fftSection)),'Color','k');

%% Reference-style comparison: log frequency and explicitly normalised peaks
% Page 19 appears to show 0 dB peaks. This is a display comparison, not a gain change.
sectionNormalisedDB = sectionMagnitudeDB - max(sectionMagnitudeDB,[],1);
logFrequencyBins = fftFrequencyHz > 0; % log(0) is undefined; omit DC here only.
fftReferenceFigure = figure('Name','Section 192 FFT - log frequency comparison', ...
    'Color','w','Position',[100 100 950 850]);
for fftStage = 1:3
    subplot(3,1,fftStage);
    semilogx(fftFrequencyHz(logFrequencyBins),sectionNormalisedDB(logFrequencyBins,fftStage), ...
        'Color',[0.15 0.48 0.75],'LineWidth',1.5);
    xlim([3 1100]);
    ylim([-100 0]);
    xlabel('Frequency (Hz)');
    ylabel('Normalised magnitude (dB)');
    title(fftStageTitles{fftStage});
    grid on;
    set(gca,'Color','w','XColor','k','YColor','k','XMinorGrid','on');
    set(get(gca,'Title'),'Color','k');
end
sgtitle('Section 192: logarithmic frequency, each response normalised to 0 dB','Color','k');

%% Slide 22: three-tone displacement before and after spatial differentiation
tones = [250 1000 4000];
time = (0:2399)' / fs;
stageInput = sum(sin(2*pi*time*tones), 2);
s = zeros(numel(time), N);
for m = 1:N
    a = [1 -b1_values(m) b2_values(m)];
    b = Gz_values(m) * [1 -a1_prime_values(m) a2_prime_values(m)];
    s(:,m) = filter(Gp_values(m), a, stageInput);
    stageInput = filter(b, 1, s(:,m));
end
d = -diff(s, 1, 2);
e = -diff(d, 1, 2);
row = 2241;
profiles = {s(row,:), d(row,:), e(row,:)};
names = {'Original displacement','First spatial difference','Second spatial difference'};
toneFig = figure('Name','Slide 22: three tones','Color','w');
tiledlayout(3,1);
for k = 1:3
    nexttile;
    plot(1:numel(profiles{k}), profiles{k});
    xlim([1 N]); grid on; ylabel('Amplitude'); title(names{k});
end
xlabel('Membrane section');
sgtitle(sprintf('250 Hz, 1 kHz and 4 kHz at %.1f ms', 1000*time(row)));

%% Slide 22: frequency selectivity at ten membrane sections
sections = round(linspace(20, N-2, 10));
L = size(impulseDisplacement, 1);
bins = 1:(floor(L/2)+1);
hz = (bins-1)' * fs/L;
responses = {impulseDisplacement(:,sections), impulseSecondDiff(:,sections)};
labels = {'Original displacement','Second spatial difference'};
fftFig = figure('Name','Slide 22: ten sections','Color','w');
tiledlayout(2,1);
for k = 1:2
    H = fft(responses{k}, L, 1);
    mag = abs(H(bins,:));
    db = 20*log10(max(mag ./ max(mag,[],1), 1e-12));
    nexttile;
    colororder(turbo(numel(sections)));
    semilogx(hz(2:end), db(2:end,:));
    xlim([hz(2) fs/2]); ylim([-80 2]); grid on;
    ylabel('Normalised magnitude (dB)'); title(labels{k});
end
xlabel('Frequency (Hz)');
legend(compose('Section %d',sections),'Location','southwest','NumColumns',2);

%% Reflection Question 4: quality-factor experiments
% Question 4: compare the same section and output stage for five Q settings.
qSettings = [8 16; 4 16; 16 16; 8 8; 8 32];
qLength = 32768; qFs = 16000; qSection = 192;
qFrequency = (0:qLength/2)'*qFs/qLength;
qTime = (0:qLength-1)'/qFs*1000;
qImpulse = zeros(qLength,5); qMagnitude = zeros(qLength/2+1,5);
for qRun = 1:5
    qInput = zeros(qLength,1); qInput(1) = 1;
    qOutputs = zeros(qLength,3);
    for qIndex = 1:qSection+2
        qFp = 7500*10^(-0.667*(qIndex-1)*3.5/512);
        qFz = 7580;
        if qIndex > 1
            qFz = 0.985*7500*10^(-0.667*(qIndex-2)*3.5/512);
        end
        qRp = 1-pi*(qFp/qSettings(qRun,1))/qFs;
        qRz = 1-pi*(qFz/qSettings(qRun,2))/qFs;
        qA = [1 -2*qRp*cos(2*pi*qFp/qFs) qRp^2];
        qB = [1 -2*qRz*cos(2*pi*qFz/qFs) qRz^2];
        qDisplacement = filter(sum(qA),qA,qInput);
        qInput = filter(qB/sum(qB),1,qDisplacement);
        if qIndex >= qSection
            qOutputs(:,qIndex-qSection+1) = qDisplacement;
        end
    end
    qImpulse(:,qRun) = qOutputs(:,1)-2*qOutputs(:,2)+qOutputs(:,3);
    qH = abs(fft(qImpulse(:,qRun)));
    qMagnitude(:,qRun) = qH(1:qLength/2+1);
end
qDB = 20*log10(max(qMagnitude./max(qMagnitude,[],1),1e-12));
qNormalisedImpulse = qImpulse./max(abs(qImpulse),[],1);
qMetrics = zeros(5,5);
for qRun = 1:5
    [~,qPeak] = max(qMagnitude(:,qRun));
    qLeft = find(qDB(1:qPeak,qRun)<=-3,1,'last');
    qRight = qPeak-1+find(qDB(qPeak:end,qRun)<=-3,1);
    qBW = qFrequency(qRight)-qFrequency(qLeft);
    qEnergy = cumsum(qImpulse(:,qRun).^2);
    qT99 = qTime(find(qEnergy>=0.99*qEnergy(end),1));
    qMetrics(qRun,:) = [qSettings(qRun,:) qFrequency(qPeak) qBW qT99];
end
disp('Qp Qz peakHz 3dBbandwidthHz time99energyMs');disp(qMetrics);
assert(all(isfinite(qImpulse),'all'));
for qGroup = 1:2
    qRuns = [1 2 3];
    if qGroup == 2
        qRuns = [1 4 5];
    end
    qFigure = figure('Color','w','Position',[80 80 1000 800]);
    tiledlayout(2,1);
    qLabels = compose('Qp=%g, Qz=%g',qSettings(qRuns,1),qSettings(qRuns,2));
    nexttile;plot(qFrequency,qDB(:,qRuns),'LineWidth',1.3);
    xlim([0 1800]);ylim([-80 2]);grid on;
    xlabel('Frequency (Hz)');ylabel('Normalised magnitude (dB)');
    legend(qLabels,'Location','southwest');title('Section 192 after two spatial differences');
    nexttile;plot(qTime,qNormalisedImpulse(:,qRuns),'LineWidth',1);
    xlim([0 100]);grid on;xlabel('Time from impulse (ms)');ylabel('Normalised displacement');
    legend(qLabels);title('Impulse response, each curve scaled to unit peak');
end

%% Page 21: steady-state pressure and differentiated-displacement envelopes
envelopePeriod = round(fs/1000);
envelopeRows = size(sinePressure,1)-envelopePeriod+1:size(sinePressure,1);
envelopeFigure = figure('Name','Page 21: steady-state envelopes','Color','w');
tiledlayout(2,1);
nexttile;
plot(1:N,sinePressure(envelopeRows,:).');
hold on; xline(192,'--k','Section 192'); grid on; xlim([1 N]);
xlabel('Section number'); ylabel('Pressure');
title('1 kHz pressure at 16 equally spaced instants');
nexttile;

plot(1:N-2,sineSecondDiff(envelopeRows,:).');
hold on; xline(192,'--k','Section 192'); grid on; xlim([1 N]);
xlabel('Section number'); ylabel('Second spatial difference');
title('1 kHz displacement after two spatial differences');
pressureEnvelope = max(abs(sinePressure(envelopeRows,:)),[],1);
displacementEnvelope = max(abs(sineSecondDiff(envelopeRows,:)),[],1);
[~,envelopePeakSection] = max(displacementEnvelope);
fprintf('Envelope: peak section %d; pressure at 1/192/250: %.8g %.8g %.8g\n', ...
    envelopePeakSection,pressureEnvelope([1 192 250]));

%% Reflection Question 5: bypass notches in a separate simulation
% Keep the original coefficients and output matrices for the baseline comparison.
bypassImpulseInput = impulse;
bypassSineInput = sinusoid;
bypassSineAmplitude = zeros(1,N);
bypassSection192Impulse = zeros(numSamples,1);
for sectionIndex = 1:N
    resonatorA = [1 -b1_values(sectionIndex) b2_values(sectionIndex)];
    bypassImpulseOutput = filter(Gp_values(sectionIndex),resonatorA,bypassImpulseInput);
    bypassSineOutput = filter(Gp_values(sectionIndex),resonatorA,bypassSineInput);
    % Directly pass displacement to the next resonator, bypassing its notch.
    bypassImpulseInput = bypassImpulseOutput;
    bypassSineInput = bypassSineOutput;
    if sectionIndex == 192
        bypassSection192Impulse = bypassImpulseOutput;
    end
    % Scale before squaring because bypassed amplitudes can be extremely large.
    finalWindow = bypassSineOutput(end-159:end);
    windowScale = max(abs(finalWindow));
    if windowScale > 0
        bypassSineAmplitude(sectionIndex) = windowScale*sqrt(2*mean((finalWindow/windowScale).^2));
    end
end
baselineFinalWindow = sineDisplacement(end-159:end,:);
baselineSineAmplitude = sqrt(2*mean(baselineFinalWindow.^2,1));
notchFFT = fft([impulseDisplacement(:,192) bypassSection192Impulse],numSamples,1);
notchBins = 1:floor(numSamples/2)+1;
notchFrequency = (notchBins-1)'*fs/numSamples;
notchDB = 20*log10(max(abs(notchFFT(notchBins,:)),1e-300));
[~,notch1kBin] = min(abs(notchFrequency-1000));
fprintf('Notch experiment: section 192 at 1 kHz, baseline %.8f dB, bypassed %.8f dB\n', ...
    notchDB(notch1kBin,1),notchDB(notch1kBin,2));
assert(all(isfinite(bypassSineAmplitude)) && all(isfinite(bypassSection192Impulse)));
notchFigure = figure('Name','Question 5: notch removal','Color','w');
tiledlayout(2,1);
nexttile;
plot(1:N,20*log10(max([baselineSineAmplitude; bypassSineAmplitude].',1e-300)));
grid on; xlabel('Section'); ylabel('Amplitude (dB re input)');
title('1 kHz displacement amplitude over the final ten cycles');
legend('Original notches','Notches bypassed','Location','best');
nexttile;
plot(notchFrequency,notchDB);
xlim([0 2000]); grid on; xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
title('Section 192 displacement impulse-response FFT');
legend('Original notches','Notches bypassed','Location','best');
% The final-window sinusoidal amplitude can retain transients in the bypassed case.

%% Reflection Question 6: remove 1 kHz at 75 ms and measure its decay
removalTime = (0:4799)'/fs;
switchOffTime = 0.075;
middleComponent = sin(2*pi*1000*removalTime);
switchedComponent = middleComponent;
switchedComponent(removalTime >= switchOffTime) = 0;
continuingComponents = sin(2*pi*250*removalTime)+sin(2*pi*4000*removalTime);
% Columns are switched three-tone input, continuing reference, and isolated switched 1 kHz.
removalStageInput = [continuingComponents+switchedComponent, ...
    continuingComponents+middleComponent, switchedComponent];
removalTargets = [250 1000 4000];
removalSections = zeros(1,3);
for toneIndex = 1:3
    [~,removalSections(toneIndex)] = min(abs(fp_values-removalTargets(toneIndex)));
end
% Store only each selected section and the next two needed for spatial differences.
removalStoredSections = unique([removalSections removalSections+1 removalSections+2]);
removalStoredOutput = zeros(numel(removalTime),3,numel(removalStoredSections));
for sectionIndex = 1:N
    resonatorA = [1 -b1_values(sectionIndex) b2_values(sectionIndex)];
    notchB = Gz_values(sectionIndex)* ...
        [1 -a1_prime_values(sectionIndex) a2_prime_values(sectionIndex)];
    removalOutput = filter(Gp_values(sectionIndex),resonatorA,removalStageInput);
    storedIndex = find(removalStoredSections == sectionIndex,1);
    if ~isempty(storedIndex)
        removalStoredOutput(:,:,storedIndex) = removalOutput;
    end
    removalStageInput = filter(notchB,1,removalOutput);
end
removalSecondDiff = zeros(numel(removalTime),3,3);
for toneIndex = 1:3
    [~,storedIndices] = ismember(removalSections(toneIndex)+(0:2),removalStoredSections);
    removalSecondDiff(:,:,toneIndex) = removalStoredOutput(:,:,storedIndices(1)) ...
        -2*removalStoredOutput(:,:,storedIndices(2))+removalStoredOutput(:,:,storedIndices(3));
end
assert(all(isfinite(removalSecondDiff),'all'));
removalFigure = figure('Name','Question 6: tone removal','Color','w');
tiledlayout(3,1);
for toneIndex = 1:3
    nexttile;
    plot(removalTime*1000,removalSecondDiff(:,2,toneIndex),'Color',[0.7 0.7 0.7]);
    hold on;
    plot(removalTime*1000,removalSecondDiff(:,1,toneIndex),'Color',[0.1 0.4 0.8]);
    xline(switchOffTime*1000,'--r');
    xlim([50 150]); grid on; xlabel('Time (ms)'); ylabel('Second difference');
    title(sprintf('Section %d: local tuning %.1f Hz', ...
        removalSections(toneIndex),fp_values(removalSections(toneIndex))));
    legend('All tones continue','1 kHz removed','Location','best');
end
isolatedMiddleResponse = removalSecondDiff(:,3,2);
decayWindowSamples = round(fs/1000);
decayEnvelope = max(abs(reshape(isolatedMiddleResponse,decayWindowSamples,[])),[],1);
decayTime = ((0:numel(decayEnvelope)-1)*decayWindowSamples+decayWindowSamples/2)/fs;
preSwitchAmplitude = max(decayEnvelope(decayTime>0.05 & decayTime<switchOffTime));
lastAboveThreshold = find(decayTime>=switchOffTime & decayEnvelope>=0.01*preSwitchAmplitude,1,'last');
assert(~isempty(lastAboveThreshold) && lastAboveThreshold<numel(decayEnvelope), ...
    'Extend the simulation: decay below 1 percent was not confirmed.');
settledFromTime = lastAboveThreshold*decayWindowSamples/fs;
settlingAfterSwitchMs = 1000*(settledFromTime-switchOffTime);
fprintf('Tone removal: section %d; pre-switch amplitude %.9g; below 1 percent from %.1f ms; settling interval %.1f ms\n', ...
    removalSections(2),preSwitchAmplitude,settledFromTime*1000,settlingAfterSwitchMs);
decayFigure = figure('Name','Question 6: isolated 1 kHz decay','Color','w');
plot(decayTime*1000,20*log10(max(decayEnvelope/preSwitchAmplitude,1e-12)));
hold on; xline(switchOffTime*1000,'--r','Switch-off'); yline(-40,':k','1% amplitude');
xlim([50 150]); ylim([-100 5]); grid on;
xlabel('Time (ms)'); ylabel('Relative amplitude (dB)');
title('Section 193: isolated 1 kHz component, 1 ms peak windows');
