function atf_write_seq(varargin)
% create the sequence files for looping star in pulseq
% by David Frey (djfrey@umich.edu)
%
% inputs:
% sys - pulseq mr system structure
% dir - output directory name
% tr - repetition time (ms)
% fov - field of view (cm)
% N_nom - nominal 3D matrix size
% dummyshots - number of dummy shots (disdaqs) to play
% nrep - number of rotation sequence repetitions
% nint - number of interleaves (2D in-plane rotations)
% nprj - number of projections (3D thru-plane rotations)
% nspokes - number of looping star spokes
% t_seg - time per spoke (us)
% t_rf - rf hard pulse width (us)
% fa - flip angle (deg)
% plotseq - option to plot the sequence
% pislquant - number of TRs to use for prescan
% writepge - option to convert seq to pge file
%
% output files:
% lps.seq file - seq file for pulseq
% lps.pge file - seq file for pge2 interpreter
% seq_args.h5 - .h5 file containing copy of input arguments
%

    % set default arguments
    arg.sys = atfutl.get_sys_defaults('ge'); % pulseq mr system structure
    arg.dir = pwd; % output directory name
    arg.tsweep = 10.24; % time per sweep (s) good: 10.24
    arg.tseg = 128; % segment length (ms) good: 128
    arg.tdel = 1000; % delay between sweeps (ms)
    arg.ndir = 10; % number of directions (3 = 1 for each axis)
    arg.navg = 5; % number of averages per direction
    arg.fmin = 20; % minimum frequency to test (Hz)
    arg.fmax = 20e3; % maximum frequency to test (Hz)
    arg.fmark = 2e3; % marker frequency (Hz)
    arg.maxGradPerc = 75; % maximum operating gradient (percentage of hardware max)
    arg.maxSlewPerc = 75; % maximum operating slew rate (percentage of hardware max)
    arg.dummyshots = 0; % number of dummy shots
    arg.psd_rf_wait = 100e-6; % RF–gradient delay (s), GE scanner-specific
    arg.psd_grd_wait = 100e-6;   % ADC–gradient delay (s), scanner-specific
    arg.coil = 'xrm'; % GE coil model
    arg.dwell = 4; % ADC sample rate (us)
    arg.plotseq = false; % option to plot the sequence
    arg.pislquant = 1; % number of dummy TRs to use for prescan
    arg.writepge = true; % option to convert seq to pge file
    
    % parse arguments
    arg = vararg_pair(arg,varargin);
    
    % initialize sequence object
    seq = mr.Sequence(arg.sys);
    warning('OFF', 'mr:restoreShape');

    % check timings
    if mod(arg.tsweep, arg.tseg*1e-3)
        error('sweep time must be divisible by segment length')
    end
    if mod(arg.tsweep, arg.sys.gradRasterTime*arg.sys.adcSamplesDivisor)
        error('sweep time must be divisible by raster time and samples divisor')
    end
    if mod(arg.tseg*1e-3, arg.sys.gradRasterTime*arg.sys.adcSamplesDivisor)
        error('segment length must be divisible by raster time and samples divisor')
    end

    % get max grad and max slew
    maxSlew = arg.sys.maxSlew * arg.maxSlewPerc/100;
    maxGrad = arg.sys.maxGrad * arg.maxGradPerc/100;
    seglen = arg.tseg*1e-3 / arg.sys.gradRasterTime;
    nseg = floor(arg.tsweep / (arg.tseg*1e-3)) + 1;

    % create marker gradient
    arg.fmark = 1/(arg.tseg*1e-3) * round(arg.tseg*1e-3 * arg.fmark);
    g_marker = @(t) min(maxSlew ./ (2*pi*arg.fmark), maxGrad) * sin(2*pi*arg.fmark*t);
    t_mark = arg.sys.gradRasterTime * (0.5:seglen-0.5);
    g_mark = mr.makeArbitraryGrad('x', g_marker(t_mark).', ...
            'system', arg.sys, ...
            'first', 0, ...
            'last', 0);

    % create gradient chirp
    g_full = atfutl.genchirp(arg.fmin, arg.fmax, arg.tsweep, ...
        arg.tseg, maxGrad, maxSlew);

    % get individual segments
    g_segs = {};
    for s = 1:nseg
        tstart = (s-1) * arg.tseg*1e-3;
        tend = s * arg.tseg*1e-3;
        t_wav = tstart + arg.sys.gradRasterTime * (0.5:seglen-0.5);
        gstart = g_full(tstart);
        gend = g_full(tend);
        g_wav = g_full(t_wav);
        g_segs{s} = mr.makeArbitraryGrad('z', g_wav(:).', ...
            'system', arg.sys, ...
            'first', gstart, ...
            'last', gend);
    end

    % create dummy RF and ACQ
    [rf, ~] = mr.makeSincPulse(2*pi/180, ...
        'Duration', arg.sys.gradRasterTime*arg.sys.adcSamplesDivisor*1000, ...
        'SliceThickness', 0.1, ...
        'apodization', 0.5, ...
        'use', 'excitation', ...
        'timeBwProduct', 4, ...
        'system', arg.sys);
    delay = mr.makeDelay(arg.tdel*1e-3);
    adc = mr.makeAdc(arg.sys.adcSamplesDivisor*100, ...
        'Dwell', arg.sys.gradRasterTime, ...
        'system', arg.sys);
    
    % define sequence blocks
    for i = (-arg.dummyshots-arg.pislquant+1):arg.ndir*arg.navg

        if i <= -arg.pislquant % dummy TR
            lbl = mr.makeLabel('SET','TRID',2);
            seq.addBlock(rf,lbl);
            seq.addBlock(delay,lbl);
        elseif i < 1 && i > -arg.pislquant % receive gain calib TR
            lbl = mr.makeLabel('SET','TRID',3);
            seq.addBlock(rf,lbl);
            seq.addBlock(delay);
            seq.addBlock(adc);
            seq.addBlock(delay);
        else % chirps
            lbl = mr.makeLabel('SET','TRID',4);
            seq.addBlock(g_mark,lbl)
            lbl = mr.makeLabel('SET','TRID',1);
            i_dir = floor((i-1)/arg.navg) + 1;
            switch i_dir
                case 1 % rotate z to x (90° rotation about y)
                    R = [0, 0, 1; 0, 1, 0; -1, 0, 0];
                case 2 % rotate z to y (90° rotation about x)
                    R = [1, 0, 0; 0, 0, -1; 0, 1, 0];
                case 3 % z stays z
                    R = eye(3);
                otherwise % golden angle directions
                    R = atfutl.rot_3dtga(i_dir-2,1);
            end
            rot = mr.makeRotation(R);
            seq.addBlock(g_segs{1},rot,lbl)
            for s = 2:nseg
                seq.addBlock(g_segs{s},rot);
            end
            seq.addBlock(delay);
        end

    end
    
    % check whether the timing of the sequence is correct
    [ok, error_report] = seq.checkTiming;
    if (ok)
        fprintf('Timing check passed successfully\n');
    else
        fprintf('Timing check failed! Error listing follows:\n');
        fprintf([error_report{:}]);
        fprintf('\n');
    end
    
    % write out sequence and save args
    seq.setDefinition('FOV', 0.2*ones(1,3));
    seq.setDefinition('Name', 'atf');
    seq.write([arg.dir,'/atf.seq']);
    if arg.writepge
        ceq = seq2ceq([arg.dir,'/atf.seq']);
        sysGE = pge2.opts(arg.psd_rf_wait, arg.psd_grd_wait,...
            mr.convert(arg.sys.maxB1,'Hz','mT')*10, ... % max rf amplitude (G)
            mr.convert(arg.sys.maxGrad,'Hz/m','mT/m')*0.1, ... % max gradient amplitude (G/cm)
            mr.convert(arg.sys.maxSlew,'Hz/m/s','T/m/s')*0.1, ... % max slew rate (G/cm/ms)
            arg.coil, ... % coil model
            'GRAD_UPDATE_TIME', 4e-6, ...
            'segment_dead_time', arg.sys.gradRasterTime*4, ...
            'RF_UPDATE_TIME', arg.sys.rfRasterTime, ...
            'adc_raster_time', arg.sys.adcRasterTime, ...
            'adc_ringdown_time', arg.sys.adcDeadTime, ...
            'rf_dead_time', arg.sys.rfDeadTime, ...
            'rf_ringdown_time', arg.sys.rfRingdownTime, ...
            'gamma', arg.sys.gamma*1e-4 ... % GMR (Hz/G)
            );
        params = pge2.check(ceq,sysGE,'wt',[0,0,0]); % override pns checks
        pge2.writeceq(ceq, [arg.dir,'/atf.pge'], ...
            'sysGE', sysGE, 'pislquant', min(arg.pislquant,1), 'params', params);
    end
    if exist([arg.dir,'/seq_args.h5'], 'file')
        delete([arg.dir,'/seq_args.h5']);
    end
    atfutl.saveh5struct([arg.dir,'/seq_args.h5'], arg);
    
    % the sequence is ready, so let's see what we got
    if arg.plotseq
        figure
        seq.plot();
    end

end
