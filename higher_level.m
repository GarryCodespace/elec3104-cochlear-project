%% Higher-level Task 1: short-time cochlear spectrum analyser
% At 16 kHz, 2000 samples span a 125 ms record. Each row is one time sample.
fs = 16000;
numSamples = 2000;
time = (0:numSamples-1)'/fs;

% The cochlear filter bank is the same as in assignment.m, but the hair cell
bank = passLevelBank(fs);   
centreHz = bank.fp(1:end-2);     % Left section of each three-section difference
% The 30 Hz cutoff controls how quickly the hair cell follows changes in level.
% The coefficient c0 is the fraction of the previous output carried forward.
fc = 30;
c0 = exp(-2*pi*fc/fs);
% Read the envelope every 256 samples. The last complete interval ends at
% 112 ms (sample 1792, MATLAB row 1793).
% read the hair cell every
hop = round(0.016*fs);
readRows = 1 + (hop:hop:numSamples-1);  % Row 1 is t = 0
row = readRows(end);
fprintf('Readout: %.0f ms, row %d. Hair cell coefficient: %.8f\n',1000*time(row),row,c0);

%% Page 6: two-tone reference
referenceTones = [80.41 1010];
% time is a column and referenceTones is a row, giving one sine wave per column.
% Summing across columns mixes the two tones at each time sample.
referenceInput = sum(sin(2*pi*time*referenceTones),2);
% e holds signed displacement after two spatial differences. v holds the
% smoothed hair-cell levels. Columns in both matrices correspond to sections.
[e, v] = analyseCochlea(referenceInput,bank,c0);
referenceReads = v(readRows,:);
referenceLevel = referenceReads(end,:);
% Search the measured levels for peaks. The lecture labels 192 and 433 by
% their nominal tuning. The measured maxima can shift with the readout time.
referencePeaks = dominantPeaks(referenceLevel,2);
disp('Two-tone hair cell maxima')
disp(table(referencePeaks',centreHz(referencePeaks)',referenceLevel(referencePeaks)', ...
    'VariableNames',{'Section','Centre_Hz','HairCellLevel'}))

% Compare both processing stages at the same instant. The circles in the
% lower panel mark the sections with the two strongest local maxima.
twoToneFigure = reportFigure('Two-tone reference');
tiledlayout(2,1,'TileSpacing','compact');
nexttile
plot(e(row,:)); xlim([1 512]); grid on
ylabel('Displacement'); title('After two spatial differences');
nexttile
plot(referenceLevel); hold on
plot(referencePeaks,referenceLevel(referencePeaks),'o');
for k = referencePeaks
    text(k-4,referenceLevel(k),sprintf('  %d',k),'HorizontalAlignment','right');
end
xlim([1 512]); ylim([0 1.18*max(referenceLevel)]); grid on
xlabel('Filter number (base to apex)'); ylabel('Hair cell level');
title(sprintf('Inner hair cell output at %.0f ms',1000*time(row)));

%% Page 7: four tones and FFT of the same input
tones = [160 400 1008 2400];       % All on 8 Hz bins for this record length
fourInput = sum(sin(2*pi*time*tones),2);
[~, fourV] = analyseCochlea(fourInput,bank,c0);
fourReads = fourV(readRows,:);
fourLevel = fourReads(end,:);
% Use one reference level across the whole snapshot so differences in
% peak height between channels remain visible.
fourDB = relativeDB(fourLevel);
fourPeaks = dominantPeaks(fourLevel,numel(tones));
fourPeaks = fliplr(fourPeaks);     % Order by increasing centre frequency

% Check whether starting from rest still changes this particular snapshot.
% The extra run uses a phase-continuous warm-up before the same 2000 samples.
warmTime = (-numSamples:numSamples-1)'/fs;
[~, warmV] = analyseCochlea(sum(sin(2*pi*warmTime*tones),2),bank,c0);
% The extra samples shift the row index. Compare the same tone phases and
% physical instant in both runs to measure the effect of starting from rest.
warmLevel = warmV(numSamples+row,:);
settlingError = 100*max(abs(warmLevel-fourLevel))/max(warmLevel);
warmPeaks = fliplr(dominantPeaks(warmLevel,numel(tones)));
peakStartErrorDB = max(abs(20*log10(fourLevel(fourPeaks)./warmLevel(fourPeaks))));
fprintf('Start-up difference at snapshot: %.4f %% of warm-start peak\n',settlingError);
fprintf('Warm-start peak sections: %s; largest peak level change: %.4f dB\n', ...
    mat2str(warmPeaks),peakStartErrorDB);

% The FFT measures the tones present in the input. For real input the two
% sides mirror each other, so keep DC through fs/2. Bin spacing is fs/N.
fftMagnitude = abs(fft(fourInput));
fftDB = relativeDB(fftMagnitude(1:floor(numSamples/2)+1));
fftHz = (0:floor(numSamples/2))'*fs/numSamples;
fftPeaks = dominantPeaks(fftMagnitude(1:numel(fftHz)),numel(tones));
% Each row pairs an input tone with its FFT peak and the nominal centre
% frequency of the cochlear channel where the measured level peaks.
results = table(tones',fftHz(fftPeaks),fftDB(fftPeaks),fourPeaks', ...
    centreHz(fourPeaks)',fourDB(fourPeaks)', ...
    'VariableNames',{'Input_Hz','FFT_Hz','FFT_dB','Section','Centre_Hz','HairCell_dB'});
disp(results)
% Equal tones on exact FFT bins should all reach 0 dB relative to the maximum.
% Rectification and smoothing should give finite, nonnegative channel levels.
assert(isequal(fftHz(fftPeaks),tones') && max(abs(fftDB(fftPeaks)))<1e-8);
assert(isequal(size(fourReads),[numel(readRows),510]) && all(isfinite(fourV(:))) && all(fourV(:)>=0));

fourToneFigure = reportFigure('Four-tone validation');
tiledlayout(2,1,'TileSpacing','compact');
nexttile
plot(fourDB); hold on; plot(fourPeaks,fourDB(fourPeaks),'o');
for k = fourPeaks
    text(k,fourDB(k)+2,sprintf('%.0f Hz',centreHz(k)),'HorizontalAlignment','center');
end
xlim([1 512]); ylim([-65 9]); grid on
xlabel('Filter number (base to apex)'); ylabel('Relative level (dB)');
title(sprintf('Cochlear spectrum at %.0f ms',1000*time(row)));
nexttile
plot(fftHz,fftDB); hold on; plot(fftHz(fftPeaks),fftDB(fftPeaks),'o');
xlim([0 2800]); ylim([-65 6]); grid on
xlabel('Frequency (Hz)'); ylabel('Relative magnitude (dB)'); title('FFT of the four-tone input');

%% Readout interval: same smoothed signal sampled on two grids
% Reading twice as often gives more snapshots of the same 30 Hz envelope.
% Every second 8 ms reading falls exactly on a 16 ms reading.
readRows8 = 1 + (hop/2:hop/2:numSamples-1);
fourReads8 = fourV(readRows8,:);
assert(isequal(fourReads8(2:2:end,:),fourReads));
fprintf('8 ms and 16 ms readouts: %d and %d frames. Shared frames identical.\n', ...
    size(fourReads8,1),size(fourReads,1));

%% Resolution at a fixed instant: move the upper tone towards 1 kHz
% test how close two tones can be before the cochlear output merges them into one peak.
spacings = [250 150 100 50 20 10];
band = find(centreHz >= 800 & centreHz <= 1500);
resolutionFigure = reportFigure('Close-tone resolution');
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
for spacing = spacings
    pair = [1000 1000+spacing];
    [~, pairV] = analyseCochlea(sum(sin(2*pi*time*pair),2),bank,c0);
    % Use the same time and frequency band for every pair. Beating can make
    % the apparent separation depend on which snapshot is selected.
    levelDB = relativeDB(pairV(row,band));
    % Count local peaks within 12 dB of the strongest, with 3 dB prominence.
    [heights,locations] = findpeaks(levelDB,'MinPeakHeight',-12,'MinPeakProminence',3);
    % locations indexes the selected band. Map back to full section numbers
    % before looking up centre frequencies for the plotted markers.
    peakHz = centreHz(band(locations));
    fprintf('Spacing %3d Hz: %d peaks; centres (Hz) %s\n',spacing,numel(locations),mat2str(peakHz,5));
    nexttile
    plot(centreHz(band),levelDB); hold on
    plot(peakHz,heights,'o'); xline(pair(1),':'); xline(pair(2),':');
    xlim([800 1500]); ylim([-30 3]); grid on
    xlabel('Channel centre (Hz)'); ylabel('Relative level (dB)');
    title(sprintf('%d Hz apart | %d peak(s)',spacing,numel(locations)));
end

%% Higher-level Task 2: pitch from 20 ms frames of speech (pages 12-15)
% This section can also run on its own using the Task 1 functions below.
fs = 16000;
bank = passLevelBank(fs);
c0 = exp(-2*pi*30/fs);
frameSize = round(0.020*fs);
dataFolder = fullfile(fileparts(mfilename('fullpath')),'task2_data');
harmonics = readmatrix(fullfile(dataFolder,'Harmonics_of_filters.csv'),'NumHeaderLines',1);
% Moodle CSV order: pitch (Hz), fundamental section, then sections for 2f, 3f, 4f.
assert(isequal(size(harmonics),[143 5]) && isequal(harmonics(:,2),(422:-1:280)'));

[myVoice, voiceFs] = audioread(fullfile(dataFolder,'we_were_away.wav'));

% Optional speech FFT plot (commented out).
% Count the samples in your recording.
% speechLength = length(myVoice);
%
% Calculate the FFT.
% The FFT tells us which frequencies are present in the recording.
% speechFFT = fft(myVoice);
%
% Convert the complex FFT values into amplitudes.
% Dividing by the sample count compensates for FFT scaling.
% magnitude = abs(speechFFT) / speechLength;
%
% Keep frequencies from 0 Hz up to the Nyquist frequency.
% For real speech, the negative-frequency half mirrors the positive half.
% positiveBins = 1:(floor(speechLength/2) + 1);
% magnitude = magnitude(positiveBins);
%
% Account for the omitted negative-frequency half.
% DC stays unchanged. For even lengths, Nyquist also stays unchanged.
% if rem(speechLength,2) == 0
%     magnitude(2:end-1) = 2 * magnitude(2:end-1);
% else
%     magnitude(2:end) = 2 * magnitude(2:end);
% end
%
% Convert FFT bin numbers into frequencies in Hz.
% frequencyHz = (0:floor(speechLength/2))' * voiceFs / speechLength;
%
% Plot the speech magnitude spectrum.
% figure;
% plot(frequencyHz, magnitude);
% xlabel('Frequency (Hz)');
% ylabel('Amplitude');
% title('FFT magnitude spectrum of my speech');
% xlim([0 voiceFs/2]);
% grid on;

[femaleVoice, femaleFs] = audioread(fullfile(dataFolder,'Female16K.wav'));
assert(voiceFs==fs && femaleFs==fs,'Both recordings must be sampled at 16 kHz.');
if usejava('desktop')
    soundsc(myVoice,fs);   % Listen to the saved recording when running interactively.
end
mine = estimateSpeechPitch(myVoice,frameSize,fs,bank,c0,harmonics);
female = estimateSpeechPitch(femaleVoice,frameSize,fs,bank,c0,harmonics);




% Read two corresponding crests by eye, using 1-based samples within each
% frame. These picks refer specifically to the supplied personal recording.
selectedFrames = [76;96];
crestSamples = [141 290;36 212];
periodSamples = crestSamples(:,2)-crestSamples(:,1);
manualHz = fs./periodSamples;
hpsHz = mine.pitchHz(selectedFrames);
pitchComparison = table(selectedFrames,crestSamples(:,1),crestSamples(:,2), ...
    periodSamples,1000*periodSamples/fs,manualHz,hpsHz,1000./hpsHz,hpsHz-manualHz, ...
    'VariableNames',{'Frame','FirstPeak','NextPeak','SamplesPerCycle','Manual_ms', ...
    'Manual_Hz','HPS_Hz','HPS_ms','Difference_Hz'});
disp(pitchComparison)

manualFigure = reportFigure('Task 2: waveform pitch measurements');
tiledlayout(2,1,'TileSpacing','compact');
for j = 1:numel(selectedFrames)
    k = selectedFrames(j);
    nexttile
    plot(1:frameSize,mine.frames(:,k)); hold on
    plot(crestSamples(j,:),mine.frames(crestSamples(j,:),k),'o');
    grid on; xlabel('Sample within frame'); ylabel('Amplitude');
    title(sprintf('Frame %d: samples %d and %d, %d samples per cycle (%.1f Hz)', ...
        k,crestSamples(j,:),periodSamples(j),manualHz(j)));
end

voiceFigure = plotSpeechContour(myVoice,fs,mine,'Personal recording');
femaleFigure = plotSpeechContour(femaleVoice,fs,female,'Female16K');
voiceFrameFigure = plotPitchFrame(mine,selectedFrames(1),harmonics,'Personal recording');
femaleFrameFigure = plotPitchFrame(female,20,harmonics,'Female16K');

% The example in slide 15 is frame 20. Its printed frequency differs from
% the frequency assigned to section 345 in the distributed CSV.
fprintf(['Female16K frame 20: section %d, %.0f Hz, %.2f ms. ' ...
    'Slide: section 345, 207 Hz. CSV section 345: %.0f Hz.\n'], ...
    female.section(20),female.pitchHz(20),female.periodMs(20),harmonics(harmonics(:,2)==345,1));

%% Higher-level Task 3: missing fundamental and regeneration (pages 17-19)
% Run this section independently. The frame numbers and baseline channels
% refer to the same recording and HPS estimator used in Task 2.
dataFolder = fullfile(fileparts(mfilename('fullpath')),'task2_data');
[speechA,fs] = audioread(fullfile(dataFolder,'we_were_away.wav'));
assert(fs == 16000);
bank = passLevelBank(fs);
c0 = exp(-2*pi*30/fs);
frameSize = round(0.020*fs);
harmonics = readmatrix(fullfile(dataFolder,'Harmonics_of_filters.csv'),'NumHeaderLines',1);
selectedFrames = [76;96];
speechPoints = missingFundamentalPath(speechA,fs);
% Play A then B at matched playback RMS for a listening comparison.
if usejava('desktop')
    comparison = speechPoints(:,1:2)./rms(speechPoints(:,1:2),1);
    soundsc([comparison(:,1); zeros(fs/2,1); comparison(:,2)],fs);
end

% Compare the SAME original winning section before filtering, after
% filtering, and after regeneration. Re-estimate pitch separately at each point.
speechRuns = cell(1,3);
pointColumns = [1 2 5];
for j = 1:3
    speechRuns{j} = estimateSpeechPitch(speechPoints(:,pointColumns(j)),frameSize,fs,bank,c0,harmonics);
end
baselineSections = speechRuns{1}.section(selectedFrames);
channelLevels = zeros(2,3);
speechPitches = zeros(2,3);
rawPitches = zeros(2,3);
periodicityHz = zeros(2,3);
for j = 1:3
    result = speechRuns{j};
    channelLevels(:,j) = result.levels(sub2ind(size(result.levels),selectedFrames,baselineSections));
    speechPitches(:,j) = result.pitchHz(selectedFrames);  % NaN if the voicing screen rejects a frame
    periodicityHz(:,j) = result.periodicityHz(selectedFrames);
    [~,win] = max(result.hps(selectedFrames,:),[],2);
    rawPitches(:,j) = harmonics(win,1);
end
levelDB = 20*log10(channelLevels./channelLevels(:,1));
disp(table(selectedFrames,baselineSections,channelLevels,levelDB,speechPitches,rawPitches, ...
    1000./speechPitches(:,3),periodicityHz,1000./periodicityHz(:,3), ...
    'VariableNames',{'Frame','Section','Levels_ABE','Level_dB_ABE', ...
    'Voiced_HPS_Hz_ABE','Raw_HPS_Hz_ABE','HPS_E_ms','Periodicity_Hz_ABE','Periodicity_E_ms'}))

channelFig = reportFigure('Task 3: original pitch channels');
tiledlayout(2,1,'TileSpacing','compact');
for j = 1:2
    k = selectedFrames(j);
    nexttile; hold on
    for p = 1:3
        plot(1:510,speechRuns{p}.levels(k,:));
    end
    xline(baselineSections(j),':'); xlim([1 510]); grid on
    ylabel('Hair cell level'); xlabel('Filter number');
    legend('A: original','B: band-limited','E: reconstructed','Location','northwest');
    title(sprintf('Frame %d | original pitch channel %d',k,baselineSections(j)));
end

% Use one common amplitude reference for the five spectra of each frame.
% A Hann window reduces leakage. Zero-padding only interpolates the FFT.
stageNames = {'A  Original','B  320-7500 Hz','C  Squared','D  60-400 Hz','E  B + D'};
fftFig = figure('Name','Task 3: speech spectra','Theme','light','Position',[100 100 1000 850]);
tiledlayout(5,2,'TileSpacing','compact','Padding','compact');
for j = 1:2
    k = selectedFrames(j);
    idx = (k-1)*frameSize+(1:frameSize);
    [freq,mag] = windowedSpectrum(speechPoints(idx,:),fs);
    db = 20*log10(max(mag/max(mag(:,1)),eps));
    for p = 1:5
        nexttile((p-1)*2+j); plot(freq,db(:,p)); grid on
        xlim([0 1600]); ylim([-100 8]);
        title(sprintf('%s | frame %d',stageNames{p},k));
        if j==1, ylabel('dB re A'); end
        if p==5, xlabel('Frequency (Hz)'); end
    end
end

% Whole-utterance spectrograms use a shared scale so the five stages can
% be compared in time. The 1.6 kHz view shows the low speech harmonics.
spectrogramFig = figure('Name','Task 3: A to E spectrograms','Theme','light','Position',[100 100 900 800]);
tiledlayout(5,1,'TileSpacing','compact','Padding','compact');
for p = 1:5
    [stft,fgrid,tgrid] = spectrogram(speechPoints(:,p),hann(320,'periodic'),160,1024,fs);
    if p==1, referenceMagnitude = max(abs(stft(:))); end
    nexttile
    imagesc(tgrid,fgrid,20*log10(max(abs(stft)/referenceMagnitude,eps)));
    axis xy; ylim([0 1600]); clim([-85 0]); colorbar
    ylabel('Hz'); title(stageNames{p});
    if p==5, xlabel('Time (s)'); end
end

% Page 19: use an exact filter centre near 180 Hz. The 2nd harmonic
% lies above 320 Hz, so the bandpass can retain harmonics 2 through 9.
[~,toneSection] = min(abs(bank.fp-180));
trueF0 = bank.fp(toneSection);
time = (0:1999)'/fs;
orders = 1:9;
syntheticA = sum(sin(2*pi*time*(trueF0*orders))./orders,2);
tonePoints = missingFundamentalPath(syntheticA,fs);
% Task 1 reads the unfiltered analyser at 16 ms intervals; the last is 112 ms.
hop16 = round(.016*fs);
[~,toneReads] = analyseCochlea(syntheticA,bank,c0,1+(hop16:hop16:numel(time)-1));
tonePitch = zeros(1,3);
toneRawPitch = zeros(1,3);
tonePeriodicityHz = zeros(1,3);
for j = 1:3
    toneRun = estimateSpeechPitch(tonePoints(:,pointColumns(j)),frameSize,fs,bank,c0,harmonics);
    [~,winner] = max(toneRun.hps(end,:));
    toneRawPitch(j) = harmonics(winner,1);
    tonePitch(j) = toneRun.pitchHz(end); % End of the sixth complete 20 ms frame
    tonePeriodicityHz(j) = toneRun.periodicityHz(end);
end
[freq,mag] = windowedSpectrum(tonePoints,fs);
[~,fbin] = min(abs(freq-trueF0));
toneFundDB = 20*log10(mag(fbin,:)/mag(fbin,1));
% Independent pitch estimate from the spacing of strong spectral peaks in B.
[~,partials] = findpeaks(mag(:,2),freq,'MinPeakProminence',max(mag(:,2))*.06, ...
    'MinPeakDistance',75);
spacingHz = median(diff(partials));
fprintf('Raw synthetic HPS A/B/E: %s Hz\n',mat2str(toneRawPitch));
fprintf('Synthetic section %d, true %.3f Hz; HPS A/B/E %s Hz; F0 A-E %s dB re A; B partials %s Hz; spacing %.2f Hz\n', ...
    toneSection,trueF0,mat2str(tonePitch),mat2str(toneFundDB,4),mat2str(partials',5),spacingHz);
fprintf('Waveform periodicity A/B/E: %s Hz. Absolute errors: %s Hz.\n', ...
    mat2str(tonePeriodicityHz,5),mat2str(abs(tonePeriodicityHz-trueF0),3));
toneFig = reportFigure('Task 3: known-pitch validation');
tiledlayout(2,1,'TileSpacing','compact');
nexttile; plot(bank.fp(1:end-2),relativeDB(toneReads(end,:))); grid on
xlim([0 2000]); ylim([-65 4]); xlabel('Channel centre (Hz)'); ylabel('Relative level (dB)');
title(sprintf('Task 1 hair-cell output at 112 ms | input fundamental %.2f Hz',trueF0));
nexttile; plot(freq,20*log10(max(mag(:,pointColumns)/max(mag(:,1)),eps))); grid on
xlim([0 1800]); ylim([-75 6]); xlabel('Frequency (Hz)'); ylabel('dB re A peak');
xline(trueF0,':');
legend('A: original','B: band-limited','E: reconstructed','Input fundamental');
title(sprintf('Band-limited pitch: HPS %.0f Hz | periodicity %.2f Hz | FFT spacing %.2f Hz', ...
    tonePitch(2),tonePeriodicityHz(2),spacingHz));


% reconstructed our first task cochlear model

function bank = passLevelBank(fs)
% Same pole/zero locations and finite-Q, unity-DC gain convention as assignment.m.
    N = 512;
    % Distance x is in centimetres from the base. As x grows towards the apex,
    % the section's nominal resonant frequency falls.
    x = (0:N-1)*(3.5/N);
    bank.fp = 7500*10.^(-0.667*x);
    fz = [7580,0.985*bank.fp(1:end-1)];
    % Dividing frequency by Q gives bandwidth in Hz (Qp = 8, Qz = 16).
    % The bandwidths determine the pole and zero radii for each section.
    rp = 1-pi*(bank.fp/8)/fs;
    rz = 1-pi*(fz/16)/fs;
    % Each row holds three filter coefficients for one section. Conjugate roots
    % at angles +/-theta give the coefficients [1, -2*r*cos(theta), r^2].
    bank.den = [ones(N,1),(-2*rp.*cos(2*pi*bank.fp/fs))',rp'.^2];
    raw = [ones(N,1),(-2*rz.*cos(2*pi*fz/fs))',rz'.^2];
    % At DC the filter polynomials equal their coefficient sums. These gains
    % set the resonator and finite-Q notch to unit gain at DC.
    bank.resGain = sum(bank.den,2);
    bank.notch = raw./sum(raw,2);
end

% The following function implements the cochlear model described in the assignment.
%  It processes an input signal through a bank of bandpass filters, 
% applies a notch filter to remove the resonant frequency, and computes the second spatial difference and hair cell output.
function [secondDiff,hairCell] = analyseCochlea(input,bank,c0,readRows)
    pressure = input(:);
    if nargin < 4
        readRows = 1:numel(pressure);  % Task 1 keeps every time sample.
    end
    numSections = numel(bank.fp);
    secondDiff = zeros(numel(readRows),numSections-2);
    hairCell = zeros(size(secondDiff));
    % Only neighbouring displacements are needed for a spatial difference.
    % Keeping one previous displacement and difference also fits longer recordings.
    previousDisplacement = zeros(size(pressure));
    previousDiff = zeros(size(pressure));

    % process each section in turn, reading the hair cell every 16 ms. The
    % first two sections cannot produce a second difference, so the output
    % matrices are two columns shorter than the number of sections.
    for m = 1:numSections
        displacement = filter(bank.resGain(m),bank.den(m,:),pressure);
        pressure = filter(bank.notch(m,:),1,displacement);
        firstDiff = previousDisplacement-displacement;
        if m >= 3
            e = previousDiff-firstDiff;  % Output m-2 uses sections m-2, m-1 and m.
            % Half-wave rectification followed by first-order smoothing in time.
            v = filter(1-c0,[1 -c0],max(e,0));
            secondDiff(:,m-2) = e(readRows);
            hairCell(:,m-2) = v(readRows);
        end
        previousDisplacement = displacement;
        previousDiff = firstDiff;
    end
end

function db = relativeDB(amplitude)
    % These are amplitudes, so use 20*log10. eps keeps a zero level finite.
    db = 20*log10(max(amplitude/max(amplitude),eps));
end

function indices = dominantPeaks(level,count)
    % Select the tallest local maxima, then return them in position order.
    [~,indices] = findpeaks(level,'SortStr','descend','NPeaks',count);
    indices = sort(indices(:).');
    assert(numel(indices)==count,'Too few local peaks.');
end

function fig = reportFigure(name)
    fig = figure('Name',name,'Position',[100 100 940 530],'Theme','light');
end

function result = estimateSpeechPitch(speech,frameSize,fs,bank,c0,harmonics)
    % Read the last sample of each complete frame. The cochlea processes
    % the whole utterance continuously, including between these readouts.
    numFrames = floor(numel(speech)/frameSize);
    readRows = (1:numFrames)*frameSize;
    result.frames = reshape(speech(1:numFrames*frameSize),frameSize,numFrames);
    result.time = (readRows'-1)/fs;
    [~,result.levels] = analyseCochlea(speech,bank,c0,readRows);
    channels = harmonics(:,2:5);
    result.hps = zeros(numFrames,size(channels,1));
    for i = 1:size(channels,1)
        % Multiply four linear hair-cell levels for each candidate pitch.
        result.hps(:,i) = prod(result.levels(:,channels(i,:)),2);
    end
    [~,winner] = max(result.hps,[],2);
    result.section = harmonics(winner,2);
    result.pitchHz = harmonics(winner,1);
    % Reject quiet or weakly repeating frames in the displayed pitch contour.
    % This screen does not change the HPS scores or select the winning pitch.
    frames = result.frames-mean(result.frames,1);
    rmsLevel = sqrt(mean(frames.^2,1));
    % Keep one extra lag on each side to recognise peaks at the pitch limits.
    lags = (round(fs/401)-1):(round(fs/90)+1);
    similarity = zeros(numel(lags),numFrames);
    for j = 1:numel(lags)
        lag = lags(j);
        a = frames(1:end-lag,:);
        b = frames(1+lag:end,:);
        similarity(j,:) = sum(a.*b,1)./max(sqrt(sum(a.^2,1).*sum(b.^2,1)),eps);
    end
    repetition = max(similarity(2:end-1,:),[],1);
    result.voiced = (rmsLevel > max(rmsLevel)*10^(-24/20) & repetition >= 0.55)';
    result.pitchHz(~result.voiced) = NaN;
    result.section(~result.voiced) = NaN;
    result.periodMs = 1000./result.pitchHz;
    % A waveform can repeat at its fundamental period even if filtering
    % removes the first harmonic. Multiples of the period also give peaks.
    % Choose the shortest lag within 5% of the best local peak in each frame.
    localPeaks = islocalmax(similarity,1);
    scores = similarity;
    scores(~localPeaks) = -Inf;
    goodPeaks = localPeaks & scores >= max(0.55,0.95*max(scores,[],1));
    [hasPeriod,firstPeak] = max(goodPeaks,[],1);
    result.periodicityHz = fs./reshape(lags(firstPeak),[],1);
    result.periodicityHz(~hasPeriod(:) | ~result.voiced) = NaN;
end

function fig = plotSpeechContour(speech,fs,result,name)
    fig = reportFigure([name ' - pitch contour']);
    tiledlayout(2,1,'TileSpacing','compact');
    ax1 = nexttile;
    plot((0:numel(speech)-1)/fs,speech); grid on
    ylabel('Amplitude'); title([name ' waveform']);
    ax2 = nexttile;
    plot(result.time,result.pitchHz,'.-'); grid on; ylim([80 415]);
    ylabel('Pitch (Hz)'); xlabel('Time (s)');
    title('HPS pitch every 20 ms (gaps indicate rejected frames)');
    linkaxes([ax1 ax2],'x'); xlim([0 numel(speech)/fs]);
end

function fig = plotPitchFrame(result,k,harmonics,name)
    fig = reportFigure(sprintf('%s - frame %d',name,k));
    tiledlayout(3,1,'TileSpacing','compact');
    nexttile
    plot(result.frames(:,k)); xlabel('Sample within frame'); ylabel('Amplitude');
    title(sprintf('%s | frame %d',name,k)); grid on
    nexttile
    plot(result.levels(k,:)); xlabel('Filter number'); ylabel('Hair cell level'); grid on
    nexttile
    plot(harmonics(:,2),result.hps(k,:)); hold on
    [score,i] = max(result.hps(k,:));
    plot(harmonics(i,2),score,'o'); xlabel('Fundamental filter number'); ylabel('HPS');
    xlim([280 422]); grid on
    title(sprintf('Largest product at filter %d (%.0f Hz)',harmonics(i,2),harmonics(i,1)));
end

function points = missingFundamentalPath(input,fs)
    % Forward-backward filtering keeps the frame times aligned in this offline test.
    b = offlineBandpass(input,[320 7500],fs);
    c = b.^2;  % Cross-products produce sums and differences of the surviving tones.
    d = offlineBandpass(c,[60 400],fs);
    points = [input b c d b+d];
end

function [freq,mag] = windowedSpectrum(signals,fs)
    n = size(signals,1);
    win = hann(n,'periodic');
    nfft = 8192;
    spectrum = fft(signals.*win,nfft,1);
    mag = abs(spectrum(1:nfft/2+1,:))/sum(win);
    mag(2:end-1,:) = 2*mag(2:end-1,:);  % One-sided amplitude, preserving DC
    freq = (0:nfft/2)'*fs/nfft;
end

function y = offlineBandpass(x,edges,fs)
    % Use second-order sections for numerical stability at the low cutoffs.
    % Adjust the single-pass Butterworth edges so the two-pass response
    % reaches -3 dB at the specified digital band limits.
    order = 6;
    warped = tan(pi*edges/fs);
    bandwidth = diff(warped)/(sqrt(2)-1)^(1/(2*order));
    centreSquared = prod(warped);
    low = 2*centreSquared/(sqrt(bandwidth^2+4*centreSquared)+bandwidth);
    high = low+bandwidth;
    [z,p,k] = butter(order,2*atan([low high])/pi,'bandpass');
    [sos,g] = zp2sos(z,p,k);
    y = filtfilt(sos,g,x);
end
