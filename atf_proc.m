bd = './'; % base directory
dirs = ["chirp_20Hz-200Hz", "chirp_200Hz-2kHz", "chirp_2kHz-20kHz"]; % name of directories containing.wav file
wav_name = "MAIN_pre.wav"; % name of target wav file

% loop through bands
nbands = length(dirs);
f_all = [];
spls = [];
ref_specs = [];
spl_specs = [];
fig1 = figure();
for i = 1:nbands
    
    % cd into directory and define file names
    wav_file = sprintf('%s/%s/%s',bd,dirs(i),wav_name);
    seq_args_file = sprintf('%s/%s/seq_args.h5',bd,dirs(i));

    % load the recording and sequence arguments
    [y,fs] = audioread(wav_file);
    N = length(y);
    t = 1/fs * (0:N-1);
    arg = atfutl.loadh5struct(seq_args_file);

    % create the padded marker waveform
    mark_dur = arg.tseg*1e-3;
    mark_spacing = 2*arg.tseg*1e-3 + arg.tsweep + arg.tdel*1e-3;
    mark_wav = sin(2*pi*arg.fmark*t) .* (t <= mark_dur);

    % cross-correlate markers to find lag
    xc = conv(y(:)', flip(mark_wav(:))', 'full');
    xc_smooth = smoothdata(abs(xc), 'movmedian', arg.tseg*1e-3*fs);
    [pks, locs] = findpeaks(xc_smooth,'MinPeakHeight',mean(xc_smooth));
    peak_idx = locs(1); % get the first peak in cc
    lag = t(peak_idx - length(mark_wav)) + arg.tseg*1e-3 / 10;

    % mask out the sweeps
    msk = (mod(t - lag, mark_spacing) >= mark_dur) ...
        & (mod(t - lag, mark_spacing) < mark_dur + arg.tsweep) ...
        & (t - lag >= 0) ...
        & (t - lag < arg.navg*arg.ndir*mark_spacing);
    spl = reshape(y(msk),[],arg.navg,arg.ndir);
    spls = cat(1,spls,spl);

    % generate reference gradients
    chirp_fun = atfutl.genchirp(arg.fmin, arg.fmax, arg.tsweep, arg.tseg, ...
        arg.sys.maxSlew * arg.maxSlewPerc/100, ...
        arg.sys.maxGrad * arg.maxGradPerc/100);
    ref = chirp_fun( 0:1/fs:arg.tsweep-1/fs );

    % get the spectrums and calculate frequency response
    L = size(spl,1);
    f = fs/L * (-L/2:L/2-1); f = f(:);
    ref_spec = fftshift(fft(ref(:)));
    spl_spec = fftshift(fft(spl,L,1),1);
    spl_spec = squeeze(mean(spl_spec,2)); % average over trials
    response = spl_spec ./ (ref_spec + 1e-3);
    [spl_smooth, cf] = poctave(abs(spl_spec(L/2:end,:)), fs, f(L/2:end), BandsPerOctave=3);
    ref_smooth = poctave(abs(ref_spec(L/2:end)), fs, f(L/2:end), BandsPerOctave=3);
    response_smooth = spl_smooth ./ (ref_smooth + 1e-3);

    % piece bands together
    f_mask = (f >= arg.fmin) & (f < arg.fmax);
    f_all = [f_all; f(f_mask)];
    ref_specs = [ref_specs; ref_spec(f_mask)]; % store reference spectrum
    spl_specs = [spl_specs; spl_spec(f_mask,:)]; % store spl spectrum

    % plot band for first direction
    figure(fig1);
    subplot(3,nbands+1,i)
    semilogx(f(L/2:end),abs(ref_spec(L/2:end)))
    xline(arg.fmin,'--r','label',sprintf('min = %.0g Hz',arg.fmin), ...
        'LabelHorizontalAlignment','left');
    xline(arg.fmax,'--r','label',sprintf('max = %.0g Hz',arg.fmax));
    xlabel('freq. (Hz)');
    ylabel('mag.');
    title(sprintf('band %d, gradient spectrum', i));

    subplot(3,nbands+1,i+nbands+1)
    semilogx(f(L/2:end),abs(spl_spec(L/2:end,1)))
    xline(arg.fmin,'--r'); xline(arg.fmax,'--r');
    title(sprintf('band %d, SPL spectrum', i));
    xlabel('freq. (Hz)');
    ylabel('mag.');

    subplot(3,nbands+1,i+2*(nbands+1))
    semilogx(f(L/2:end),20 * log10( abs(response(L/2:end,1)))), hold on
    semilogx(cf, 20 * log10( abs(response_smooth(:,1)) ), 'r', 'linewidth', 2), hold off
    xline(arg.fmin,'--r'); xline(arg.fmax,'--r');
    title(sprintf('band %d, response', i));
    xlabel('freq. (Hz)');
    ylabel('gain (dB)');

end

% get full response
responses = max(abs(ref_specs(:))) / max(abs(spl_specs(:))) * ...
    spl_specs ./ (ref_specs + 1e-3);
[spl_smooths, cf] = poctave(abs(spl_specs), fs, f_all, BandsPerOctave=3);
ref_smooths = poctave(abs(ref_specs), fs, f_all, BandsPerOctave=3);
response_smooths = max(abs(ref_specs(:))) / max(abs(spl_specs(:))) * ...
    spl_smooths ./ (ref_smooths + 1e-3);

% plot all for first direction
subplot(3,nbands+1,nbands+1)
semilogx(f_all,abs(spl_specs(:,1)))
title('full gradient spectrum');
xlabel('freq. (Hz)');
ylabel('mag.');

subplot(3,nbands+1,2*(nbands+1))
semilogx(f_all,abs(ref_specs))
title('full SPL spectrum');
xlabel('freq. (Hz)');
ylabel('mag.');

subplot(3,nbands+1,3*(nbands+1))
semilogx(f_all, 20 * log10(abs(responses(:,1)))), hold on
semilogx(cf, 20 * log10(abs(response_smooths(:,1))), '-r', 'linewidth',2), hold off
title('full response');
xlabel('freq. (Hz)');
ylabel('gain (dB)');

sgtitle('G_x spectrums and responses')

%%
t_total = 1/fs * size(spls,1);
t_wav = 0:arg.sys.gradRasterTime:arg.tsweep*3 - arg.sys.gradRasterTime;
chirp_fun = atfutl.genchirp(20, 2e3, arg.tsweep*3, arg.tseg*1e-3, ...
        arg.sys.maxSlew * arg.maxSlewPerc/100, ...
        arg.sys.maxGrad * arg.maxGradPerc/100);
plot(t_wav,chirp_fun(t_wav));
xlabel('time (s)')
xlim([0,t_total])
ylabel('amplitude (mT/m)')
set(gcf,'color','w')
set(gcf,'Position',[0,0,1000,500])
set(gca,'FontSize',20)
title('Gradient chirp waveform');
saveas(gcf,'grad_chirp.png')

%%
L2 = length(t_wav);
f_grad = 1/4e-6/L2 * (-L2/2:L2/2-1);
grad_spec = fftshift(fft(chirp_fun(t_wav)));
grad_spec = grad_spec(L2/2:end);
f_grad = f_grad(L2/2:end);
area(f_grad,abs(grad_spec))
set(gca, 'XScale', 'log');
set(gca, 'YScale', 'log');
title('Gradient spectrum');
xlim([20, 20e3])
xlabel('freq. (Hz)');
ylabel('mag.');
set(gcf,'color','w')
set(gcf,'Position',[0,0,1000,500])
set(gca,'FontSize',20)
saveas(gcf,'grad_spec.png')

%%
fps = 30; % Frames per second
samplesPerFrame = floor(fs / fps);
vWriter = vision.VideoFileWriter('audio_spec.avi', ...
    'FrameRate', fps, ...
    'AudioInputPort', true);
nframes = floor(fps * t_total);
audioData = spls(:,1); audioData = audioData(:);
for k = 1:nframes+1

    t_spl = 1/fs * (0:size(spls,1)-1);
    plot(t_spl,spls(:,1));
    xlabel('time (s)')
    xlim([0,t_total])
    ylabel('sound pressure level')
    set(gcf,'color','w')
    set(gcf,'Position',[0,0,1000,500])
    set(gca,'FontSize',20)
    title('Audio recording');
    
    if k < nframes
        xline((k-1)/fps, '--r')
    
        % Capture current figure as an image frame
        frame = getframe(gcf);
        img = frame2im(frame);
        
        % Get corresponding audio chunk
        startIdx = (k-1) * samplesPerFrame + 1;
        endIdx = min(k * samplesPerFrame, length(audioData));
        audioChunk = audioData(startIdx:endIdx);
        
        % Pad audio chunk if it's shorter than required (e.g., at the end)
        if size(audioChunk, 1) < samplesPerFrame
            audioChunk(samplesPerFrame) = 0;
        end
        
        % 4. Write frame and audio together
        step(vWriter, img, audioChunk);

    else
        saveas(gcf, 'audio_spec.png')
    end

end
release(vWriter)

%%
fps = 30;
nframes = floor(fps * t_total);
audioData = spls(:,1); audioData = audioData(:);

% create temp directory for frames
frame_dir = 'temp_frames';
mkdir(frame_dir);

% write audio
audiowrite('temp_audio.wav', audioData / max(abs(audioData)), fs);

% write frames
fig = figure('Position', [0,0,1000,500], 'Color', 'w');
t_spl = 1/fs * (0:size(spls,1)-1);

for k = 1:nframes
    clf;
    plot(t_spl, spls(:,1));
    xlabel('time (s)')
    xlim([0, t_total])
    ylabel('sound pressure level')
    set(gca, 'FontSize', 20)
    title('Audio recording');
    xline((k-1)/fps, '--r');

    % save frame
    print(fig, sprintf('%s/frame_%05d.png', frame_dir, k), '-dpng', '-r150');
end

% save final frame without line
clf;
plot(t_spl, spls(:,1));
xlabel('time (s)')
xlim([0, t_total])
ylabel('sound pressure level')
set(gca, 'FontSize', 20)
title('Audio recording');
saveas(fig, 'audio_spec.png');
close(fig);

fprintf('Frames written. Combining with ffmpeg...\n');

% combine with ffmpeg
system(sprintf(['ffmpeg -y -framerate %d -i %s/frame_%%05d.png ' ...
    '-i temp_audio.wav -c:v libx264 -pix_fmt yuv420p ' ...
    '-c:a aac -shortest audio_spec.mp4'], fps, frame_dir));

% cleanup
system(sprintf('rm -rf %s temp_audio.wav', frame_dir));
fprintf('Done: audio_spec.mp4\n');

%%
area(f_all,abs(spl_specs(:,1)))
set(gca, 'XScale', 'log');
set(gca, 'YScale', 'log');
title('Audio spectrum');
xlabel('freq. (Hz)');
xlim([20, 20e3])
ylabel('mag.');
set(gcf,'color','w')
set(gcf,'Position',[0,0,1000,500])
set(gca,'FontSize',20)
saveas(gcf,'audio_spec.png')

%%

area(f_all, 20 * log10(abs(responses(:,1))), 'BaseValue', min(20 * log10(abs(responses(:,1))))), hold on
plot(cf, 20 * log10(abs(response_smooths(:,1))), '-r', 'linewidth',4), hold off
set(gca, 'XScale', 'log');
title('Frequency response (ATF)');
xlabel('freq. (Hz)');
xlim([20 20e3])
ylabel('gain (dB)');
set(gcf,'color','w')
set(gcf,'Position',[0,0,1000,500])
set(gca,'FontSize',20)
saveas(gcf,'freq_resp.png')

%% plot response for nominal directions
fig2 = figure();
semilogx(cf,20*log(response_smooths(:,1:3)), 'linewidth', 2); 
title('Frequency response, all axes');
xlabel('freq. (Hz)');
xlim([20 20e3])
ylabel('gain (dB)');
legend(["G_x","G_y","G_z"])
set(gcf,'color','w')
set(gcf,'Position',[0,0,1000,500])
set(gca,'FontSize',20)
saveas(gcf,'freq_resp_3axes.png')

%% plot linearly predicted vs actual responses for rest of the directions
ndir = size(responses,2);
for i = 4:ndir
    R = atfutl.rot_3dtga(i-2,1);
    dir = R * [0;0;1];
    subplot(ndir-3,1,i-3)
    spl_smooth_dir = poctave(abs(spl_specs(:,1:3) * dir), fs, f_all, BandsPerOctave=3);
    pred_response = max(abs(ref_specs(:))) / max(abs(spl_specs(:))) * ...
        spl_smooth_dir ./ (ref_smooths + 1e-3);
    err = 100 * norm(20*log10(response_smooths(:,i)) - 20*log10(pred_response), 2) / norm(20*log10(response_smooths(:,i)), 2);
    semilogx(cf,20*log(pred_response), 'linewidth', 2); hold on
    semilogx(cf,20*log(response_smooths(:,i)), 'linewidth', 2); hold off
    legend(["predicted", "true"], 'location', 'southeast')
    title(sprintf('Direction: < %.2f, %.2f, %.2f >\nPrediction Error: %.3f%%', dir, err))
    ylabel('gain (dB)')
    if i == ndir
        xlabel('frequency (Hz)')
    end
    set(gca,'FontSize',20)
end
set(gcf,'color','w')
set(gcf,'Position',[0,0,800,2000])
set(gca,'FontSize',20)
saveas(gcf,'freq_resp_arb.png')
