function varargout=Multifile_Spindle_detect_v17_5s_function(handles)
% global figwindow time Transformed_Data BandFiltered_Data Data detection detectionState convScore upper_threshold lower_threshold spindleState

%%% Multifile_Spindle_detect_v17_5s_function, edited by FK 03-03-2020
%%% Designed to be used with Multifile_Spindle_dtect_v17_5s_GUI
%%% Required subscripts: fastrms.m, edfread.m, scripts from chronux_2_10.
%%% This script allows to run spindle detection on multiple datafiles which are listed on an excel sheet.

%%%%%%%%% Required inputs %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% 1. Please make a list of datafile info as an excel file with filenames (either edf or mat, but DO NOT include file extension) and EEG channel info.
%%% The list needs to have datafile names in the first column, and EEG channel number for each file in the second column.
%%% 2. Please make a sleep scoring file as an excel file with scores in single column. See acceptable scoring ID system and filename extenstions in GUI pulldown menus.
%%% 3. Please make a laser marker file as an excel file with time stamps in a single column. See acceptable filename extenstions in a GUI pulldown menu.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%% This script allows to run spindle detection blockwise using the same thresholds for all blocks.
%%% Spindle starts and ends are now defiened by taking time points where RMS data cross the lower threshold before/after the peak.
%%% RMS amplitude cut-off value (ampCutoff) is added to exclude data points with abnormally high amplitude from threshold setting.
%%% Modified lines for sub-epoch options. It now uses only the first TTL marker when there is a train of TTL markers (e.g. If 10Hz of laser train was applied for 5s (50 TTL markers) every 60s, use only the very first of 50 TTL markers as a reference time to define sub-epoch.)
%%% Minor bug fixed. An error when there's no spindle detected was fixed.
%%% Bug fixed. Previous block's spindle amplitude, duration, Hz values are now cleared when it runs blockwise analysis.
%%% Summary of blockwise analysis is now saved as a separate file at the end.
%%% Added an option (in GUI, Advanced setting--> 9.Threshold setting state --> "allX") to exclude data from threshold setting if data has a sleep scoring of "exclude" (=scoring ID is not wake or nrem or rem). Line ~185.
%%% Bug fixed. Spindles at transition from REM to WAKE was not saved correctly. Also added a transition from WAKE to REM although that is very unlikely to happen. Transition event numbers (Nth of all spindles detected) are also saved for later use.
%%% Use a band pass filter (spindle range 10-15Hz) with zero-phase delay (line around 147).
%%% Clear the script to have a better memory performance.
%%% Spindle amplitude for all states and spindle Hz for each spindle are now saved in the result file.
%%% Added an option to use standard deviation for threshold setting (in GUI, Advanced setting--> 8.Threshold setting method --> "sd").
%%% Bug fixed. Mean, Median SD of spindle amplitudes (both unnormalized and normalized) are now calculated correctly. 
%%% Bug fixed. Default values on GUI for sleep scoring epoch, upper and lower threshold ratio, threshold setting state ('nrem') are now correctly used.

%%%% Change parameters before running %%%%%%%%%%%%%%%%%%%%%%%%%%%%
version = 'Spindle_detect_v17_5s';
filenamelist = handles.filenamelist; % Excel filename that has a list of names of datafiles (either edf or mat but without file extension). The list needs to have datafile names in the first column and a channel number for each file in the second column
filetype = handles.filetype; % Datafile format 'edf' or 'mat'
% channel = handles.channel; % EEG1=1,EEG2=2 %Check channel order in fieldName
scoreFileExt = handles.scoreFileExt; % Sleep score file name extension 'Score.xlsx',' S-W Scoring.xlsx', 'Scoring.xlsx', ,'socres.xlsx', '_scores.xlsx'
scoreType = handles.scoreType; % 'number' for numerical scoring, 'text' for text scoring
scoreEpoch = handles.scoreEpoch; % Sleep scoring epoch size (s)
wake = handles.wake; % Score ID for Wake (default 1)
nrem = handles.nrem; % Score ID for NREM (default 2)
rem = handles.rem; % Score ID for REM (defautl 3)
laserFileExt = handles.laserFileExt; % Laser marker file name extension 'TTLLaser.xlsx','Laser.xlsx'
laserDur = handles.laserDur; % Laser On duration (s), If laser was not used, enter zero.
startTimeAll = handles.startTime % Start time -1 for analysis (s), e.g. if first one hr is to be used, startTime=0.  Second hr 3600 etc..
endTimeAll = handles.endTime % End time for analysis (s) e.g. end of first hr=3600, second hr=7200, third hr=10800
spindleState = handles.spindleState % Specify which sleep/wake state to use to detect spindles, 'NREM'=NREM spindles(default), 'WAKE'=Wake spindles, 'REM'=REM spindles
method = handles.method; % Choose method to define thresholds, 'mean'(default) or 'median'
spindleInterval = handles.spindleInterval; % minimum time between spindles (seconds) (default 0.5)
lower_threshRatio = handles.lower_threshRatio; % (default 1.2)
upper_threshRatio = handles.upper_threshRatio; % (default 3.5)
threshState = handles.threshState; % Specify which sleep/wake state data to use for threshold setting, 'all'(default), 'wake','nrem','rem',
lo_duration = handles.lo_duration; % minimum spindle duration (default 0.5)
hi_duration = handles.hi_duration; % maximum apindle duration (default 10)
rmsWindow = handles.rmsWindow; % multiply fs by this number to set RMS window(default 3/4)
ampCutoff = 50; % Cut-off ratio to exclude abnormally high amplitude artifacts from threshold setting
%%% Choose which smoothing function to apply to "Envelope" %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
smoothing = handles.smoothing; % 'exp'(default)= exponential weighted moving average filter, 'MA' = moving average smoothing, 'cubic'= svavitsky golay filter, 'binom'=binomial weighted moving average filter, 'none'=no smoothing,
alpha = handles.alpha; % alpha value (between zero and one, default 0.05) used for exponential weighted moving average filter. A higher value of alpha will have less smoothing.
timeBlock = handles.timeBlock; % Time block for Moving average smoothing (default 1000)
%%% Parameter for figure plotting and saving a result file %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% plotFigure = handles.plotFigure; % Enter 1 for plotting a main spindle figure at the end, 0 for skipping plotting.
figwindow = 60; % x axis length (s) for scroll plotting (default 60)
saveBigData = handles.saveBigData; % Enter 1 to save large data (Transformed_Data and BandFiltered_Data) at the end, 0 to avoid saving these data.
exclLaserPeriod = handles.exclLaserPeriod; % Enter 1 to exclude data of laser on time when computing thresholds.
stimInterval = handles.stimInterval; % Enter stimulus interval (s) (e.g. If laser stimulus is 10Hz 5s-on 55s-off, the stimulus interval is 55s)
numblock=handles.numblock; % Enter number of blocks to analyze data (e.g. For analyzing spindles for each hour of 4 hrs recording (start 0 - end 14400), number of blocks is 4. For analyzing spindles for the entire 4hr, then number of block is 1.)
subEpoch=handles.subEpoch; % Enter 1 to specify sub-epoch to use for spindle detection based on TTL laser time stamp.
epochStart=handles.epochStart; % Specify start time (s) of sub-epoch relative to TTL laser time stamp (e.g. To start the sub-epoch at the TTL laser time stamp, enter 0. To start the sub-epoch 10s after the TTL laser time stamp, enter 10. To start the sub-epoch 10s before the TTL laser time stamp, enter -10.)
epochEnd=handles.epochEnd; % Specify end time (s) of sub-epoch relative to TTL laser time stamp (e.g. To end the sub-epoch 60s after the TTL laser time stamp, enter 60.)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[num, txt] = xlsread([filenamelist,'.xlsx']);
files = txt(:,1);
ch = num(:,1);

for fn = 1:length(files)
    filename = files{fn,1};
    disp(filename)
    channel=ch(fn,1)
    
    switch filetype
        case 'edf'
            [hdr, file]= edfread([filename,'.edf']);
            DataAll=file(channel,:)';
            fs=hdr.samples(channel)/hdr.duration; % EEG sampling frequency Hz
            units=hdr.units{channel};
            clear file
        case 'mat'
            file = load([filename,'.mat']);
            fieldName = fieldnames(file);
            eval(['DataAll=file.' fieldName{channel} '.values;']);
            eval(['fs=ceil(1/file.' fieldName{channel} '.interval);']); % EEG sampling frequency Hz
            eval(['units=file.' fieldName{channel} '.units(1:2);']);
            clear file
    end
    
    switch units
        case 'VV'
            DataAll=DataAll*1000000;
        case 'mV'
            DataAll=DataAll*1000;
    end
    DataAll=DataAll((fs*startTimeAll)+1:fs*endTimeAll);
    
    %%% Load sleep score excel file %%%
    num=[];
    if strcmpi(scoreFileExt(end-2:end),'txt')
        [EPOCH,STARTTIME,ENDTIME,num,SCORE1] = importsleepscore_txt([filename,scoreFileExt]);
    elseif strcmpi(scoreFileExt(end-2:end),'tsv')
        [date,StartTime,EndTime,Epoch,num] = importsleepscore_tsv([filename,scoreFileExt]);
    else
        [num,txt]=xlsread([filename, scoreFileExt]); %
    end
    
    newtxt=[];
    switch scoreType
        case 'number'
            if ~isempty(num)
                sleepScore=num;
            else
                disp('"No sleep score found"')
                return
            end
        case 'text'
            if ~isempty(txt)
                for i=1:length(txt) %% convert text scoring to numerical scoring
                    if strcmp(txt(i),'W')||strcmp(txt(i),'Wake')
                        newtxt(i)=wake;
                    elseif strcmp(txt(i),'N')||strcmp(txt(i),'NREM')||strcmp(txt(i),'NR')
                        newtxt(i)=nrem;
                    elseif strcmp(txt(i),'R')||strcmp(txt(i),'REM')
                        newtxt(i)=rem;
                    end
                end
                sleepScore=newtxt;
            else
                disp('"No sleep score found"')
                return
            end
    end
    
    %%% Convert sleep score to match the entire length of data between startTimeAll and endTimeAll %%%
    convEpoch=scoreEpoch*fs;
    convScoreAll=[];
    for s=1:length(sleepScore)
        m=ones(convEpoch,1);
        convScoreAll((s-1)*convEpoch+1:s*convEpoch)=m*sleepScore(s);
    end
    clear sleepScore
    convScoreAll=convScoreAll((fs*startTimeAll)+1:fs*endTimeAll);
    
    
    %%% Convert TTL laser-on time to match the entire length of data between startTimeAll and endTimeAll %%%
    if laserDur>0
        ttlLaserOrig=xlsread([filename, laserFileExt]); %
        ttlLaserAll=ttlLaserOrig(find(ttlLaserOrig>startTimeAll,1,'first'):find(ttlLaserOrig<=endTimeAll,1,'last'));
        tAll = ceil(ttlLaserAll.*fs)-startTimeAll*fs;
    end
    
    %%% Bandpass filter data from 8-15Hz %%%
    bpSpiFiltIIR = designfilt('bandpassiir','DesignMethod','butter','MatchExactly', 'stopband','StopbandFrequency1', 3, 'PassbandFrequency1', 11,...
        'PassbandFrequency2', 15, 'StopbandFrequency2', 22, 'StopbandAttenuation1', 24, 'PassbandRipple', 1, 'StopbandAttenuation2', 24, 'SampleRate', fs);
    BandFiltered_DataAll=filtfilt(bpSpiFiltIIR,DataAll); % Zero-phase delay
    %     Hd=makefilter(fs); % with some phase delay
    %     BandFiltered_DataAll = step(Hd,DataAll);
    RMS_DataAll = fastrms(BandFiltered_DataAll,fs*rmsWindow); % fastrms(BandFiltered_Data,fs*rmsWindow); %2000? fs/2? fs? %hilbert(BandFiltered_Data);
    Transformed_DataAll = RMS_DataAll'.^3; %RMS_Data'.^3; %for hilbert use Transformed_Data = abs(RMS_Data'.^3);
    clear RMS_DataAll
    
    %%% Apply smoothing %%%
    switch smoothing
        case 'none'
            Transformed_DataAll = Transformed_DataAll;
        case 'exp'
            Transformed_DataAll = filter(alpha, [1 alpha-1], Transformed_DataAll);
        case 'cubic'
            Transformed_DataAll   = sgolayfilt(Transformed_DataAll, 4, 9);
        case 'MA'
            coeffMA = ones(1, timeBlock)/timeBlock;
            Transformed_DataAll = filter(coeffMA, 1, Transformed_DataAll);
        case 'binom'
            h = [1/2 1/2];
            binomialCoeff = conv(h,h);
            for n = 1:4
                binomialCoeff = conv(binomialCoeff,h);
            end
            fDelay = (length(binomialCoeff)-1)/2;
            Transformed_DataAll = filter(binomialCoeff, 1, Transformed_DataAll);
    end
    
    
    %%% Determine upper and lower thresholds %%%
    useTransformed_Data=NaN(1,length(Transformed_DataAll));
    switch threshState
        case 'all'
            useTransformed_Data=Transformed_DataAll;
        case 'allX' % Exclude data from threshold setting if it was not scored as wake/nrem/rem.
            useTransformed_Data(convScoreAll==wake|convScoreAll==nrem|convScoreAll==rem)=Transformed_DataAll(convScoreAll==wake|convScoreAll==nrem|convScoreAll==rem);
        case 'wake'
            useTransformed_Data(convScoreAll==wake)=Transformed_DataAll(convScoreAll==wake);
        case 'nrem'
            useTransformed_Data(convScoreAll==nrem)=Transformed_DataAll(convScoreAll==nrem);
        case 'rem'
            useTransformed_Data(convScoreAll==rem)=Transformed_DataAll(convScoreAll==rem);
    end
    
    %%% Exclude Data during laser period for threshold setting if requested
    if exclLaserPeriod==1
        for b=1:length(tAll)-1
            if tAll(b+1)-(tAll(b)+laserDur*fs)<(stimInterval*fs)-fs
                useTransformed_Data(tAll(b):tAll(b+1))=NaN;
            else
                useTransformed_Data(tAll(b):tAll(b)+laserDur*fs)=NaN;
            end
        end
    end
    
    %%% Exclude data points with abnormaly high amplitude from threshold setting
    useTransformed_Data(useTransformed_Data>nanmean(useTransformed_Data)*ampCutoff)=NaN;
    
    %[counts amps] = hist(envelope_peaks_amp,120); % divide the distribution peaks of the Envelope signal in 120 bins
    %[~,maxi] = max(counts); % select the most numerous bin
    %ampdist_max = amps(maxi); % peak of the amplitude distribution
    switch method
        case 'mean'
            lower_threshold = lower_threshRatio*nanmean(useTransformed_Data);
            upper_threshold = upper_threshRatio*nanmean(useTransformed_Data);
        case 'median'
            lower_threshold = lower_threshRatio*nanmedian(useTransformed_Data);
            upper_threshold = upper_threshRatio*nanmedian(useTransformed_Data);
        case 'sd'
            lower_threshold = lower_threshRatio*nanstd(useTransformed_Data);
            upper_threshold = upper_threshRatio*nanstd(useTransformed_Data);
    end
    clear useTransformed_Data
    
    
    %%%%%% Blockwise analysis starts here %%%%%%%
    %%% The same thresholds set in the previous section will be used for all blocks %%%
    Summary=[];
    for rep=1:numblock
        startTime=startTimeAll+(rep-1)*((endTimeAll-startTimeAll)/numblock);
        endTime=startTimeAll+rep*((endTimeAll-startTimeAll)/numblock);
        disp(['Block#',num2str(rep),' Hour', num2str(startTime/3600),'-',num2str(endTime/3600)])
        
        Data=DataAll(((rep-1)*((endTimeAll-startTimeAll)/numblock)*fs)+1:rep*((endTimeAll-startTimeAll)/numblock)*fs);
        %     Data=DataOrig((fs*startTime)+1:fs*endTime);
        BandFiltered_Data = BandFiltered_DataAll(((rep-1)*((endTimeAll-startTimeAll)/numblock)*fs)+1:rep*((endTimeAll-startTimeAll)/numblock)*fs);
        Transformed_Data = Transformed_DataAll(((rep-1)*((endTimeAll-startTimeAll)/numblock)*fs)+1:rep*((endTimeAll-startTimeAll)/numblock)*fs);
        convScore=convScoreAll(((rep-1)*((endTimeAll-startTimeAll)/numblock)*fs)+1:rep*((endTimeAll-startTimeAll)/numblock)*fs);
        %     %%% Convert sleep score to the length of Data in this block %%%
        %     convEpoch=scoreEpoch*fs;
        %     convScore=[];
        %     for s=1:length(sleepScore)
        %         m=ones(convEpoch,1);
        %         convScore((s-1)*convEpoch+1:s*convEpoch)=m*sleepScore(s);
        %     end
        %     convScore=convScore((fs*startTime)+1:fs*endTime);
        
        
        %%% Convert TTL laser-on time to match the length of Data in this block %%%
        if laserDur>0
            ttlLaser=ttlLaserOrig(find(ttlLaserOrig>startTime,1,'first'):find(ttlLaserOrig<=endTime,1,'last'));
            t = ceil(ttlLaser.*fs)-startTime*fs;
            laserOn=zeros(1,(endTime-startTime)*fs);
            numLaserOnNREM=0;
            numLaserOnWake=0;
            numLaserOnREM=0;
            for i=1:length(t)
                if t(i)+laserDur*fs<(endTime-startTime)*fs
                    laserOn(t(i):t(i)+laserDur*fs)=1;
                end
                if convScore(t(i))==nrem % find TTL laser-on time in NREM
                    numLaserOnNREM=numLaserOnNREM+1;
                elseif convScore(t(i))== wake % find TTL laser-on time in wake
                    numLaserOnWake=numLaserOnWake+1;
                elseif convScore(t(i))==rem % find TTL laser-on time in REM
                    numLaserOnREM=numLaserOnREM+1;
                end
            end
            numLaserOnAll=length(t);
        else
            laserOn=[];
            numLaserOnAll=NaN;
            numLaserOnNREM=NaN;
            numLaserOnWake=NaN;
            numLaserOnREM=NaN;
        end
        
        
        %% Create envelope from the peaks of rectified signal (peaks found using zero-crossing of the derivative)
        datader = diff(Transformed_Data); % x(2)-x(1), x(3)-x(2), ... + at increase, - at decrease
        posder = zeros(length(datader),1);
        posder(datader>0) = 1; % index of all points at which the rectified signal is increasing in amplitude
        diffder = diff(posder); % -1 going from increase to decrease, 1 going from decrease to increase, 0 no change
        envelope_peaks = find(diffder==-1)+1; % peak index of rectified signal
        %Envelope = Transformed_Data(envelope_samples); % peak amplitude of rectified signal
        clear datader posder
        
        
        %% Finds peaks of the envelope
        
        %envelope_peaks = envelope_samples(find(diffder==-1)+1); % peak index of Envelope signal
        envelope_peaks_amp = Transformed_Data(envelope_peaks); % peak amplitude of Envelope signal
        
        %% Finds troughs of the envelope
        envelope_troughs = find(diffder==1)+1; % trough index of Envelope signal
        envelope_troughs_amp = Transformed_Data(envelope_troughs); % peak trough of Envelope signal
        clear diffder
        
        %% Find where peaks are higher/lower than threshold
        below_troughs = envelope_troughs(envelope_troughs_amp<lower_threshold); % lower threshold corresponding to 4* the power of the most numerous bin
        %above_peaks=envelope_peaks(envelope_peaks_amp>upper_threshold & sleepsamp(envelope_peaks)<=-2); % Use this line insted of no. 60 if spindles should only be detected in S2+S3+S4
        above_peaks = envelope_peaks(envelope_peaks_amp>upper_threshold);
        
        %% For each of peaks above threshold
        spistart = NaN(length(above_peaks),1); % start of spindle (in 100Hz samples)
        spiend = NaN(length(above_peaks),1); % end of spindle (in 100Hz samples)
        
        nspi=0; % spindle count
        % for all indexes of peaks (peaks of peaks)
        i = 1;
        while i <= length(above_peaks)
            current_peak = above_peaks(i);
            % find troughs before and after current peak
            trough_before = below_troughs(find(below_troughs > 1 & below_troughs < current_peak,1,'last'));
            trough_after  = below_troughs(find(below_troughs < length(Transformed_Data) & below_troughs > current_peak,1,'first'));
            
            if ~isempty(trough_before) && ~isempty(trough_after)  % only count spindle if it has a start and end
                nspi=nspi+1;
                spistart(nspi)=find(Transformed_Data(1:current_peak)<lower_threshold,1,'last');
                spiend(nspi)=find(Transformed_Data(1:trough_after)>lower_threshold,1,'last')+1;
                %             spistart(nspi)=trough_before;
                %             spiend(nspi)=trough_after;
                if spistart(nspi)<trough_before||spiend(nspi)>trough_after
                    i
                end
                
                % if there are multiple peaks, pick the highest and skip the rest
                potential_peaks = above_peaks(above_peaks > trough_before & above_peaks < trough_after);
                [~, maxpki]=max(Transformed_Data(potential_peaks));
                current_peak=potential_peaks(maxpki);
                
                i = i+length(potential_peaks); % adjust the index to account for different max
            else
                i = i+1;
            end
        end
        
        
        %% Create the binary output vector
        switch spindleState
            case 'WAKE'
                spstate=wake;
            case 'NREM'
                spstate=nrem;
            case 'REM'
                spstate=rem;
        end
        detection = zeros(size(Data));
        detectionState = zeros(size(Data));
        spistart = spistart(~isnan(spistart));
        spiend = spiend(~isnan(spiend));
        
        if ~isempty(spistart)
            spistart_new=spistart(1);
            spiend_new=[];
            j=1;
            for i = 1:length(spistart)-1
                if  spistart(i+1)-spiend(i) >= spindleInterval*fs
                    j=j+1;
                    spistart_new(j) = spistart(i+1);
                    spiend_new(j-1) = spiend(i);
                    
                elseif spistart(i+1)-spiend(i) < spindleInterval*fs
                    spiend_new(j) = spiend(i+1);
                end
            end
            spiend_new(j)=spiend(length(spiend));
            
            duration = (spiend_new-spistart_new);
            spistart_new(duration<lo_duration*fs | duration>hi_duration*fs) = NaN;
            spiend_new(duration<lo_duration*fs | duration>hi_duration*fs) = NaN;
            spistart_new = spistart_new(isnan(spistart_new)~=1);
            spiend_new = spiend_new(isnan(spiend_new)~=1);
        else
            spistart_new=[];
            spiend_new=[];
        end
        
        spAll=0;
        for k = 1:length(spistart_new)
            detection(spistart_new(k):spiend_new(k)) = 1;
            spAll=spAll+1;
        end
        
        %%% Find spindles happened during specified period based on time stamps (e.g. Laser-on time) if requested
        if subEpoch==1
            detection_Epoch=zeros(size(Data));
            spistart_Epoch=[];
            spiend_Epoch=[];
            t_new=t(1);
            for b=1:length(t)-1 % Find the first timestamp of each laser train (if stimulus train is 10Hz for 1s, take the first of 10 timestamps and ignore the remaining 9 timesptamps happening within the 1s stimulation period.)
                if t(b+1)-(t(b)+laserDur*fs)>(stimInterval*fs)-fs
                    t_new=[t_new t(b+1)];
                end
            end
            for b=1:length(t_new)
                if t_new(b)+epochEnd*fs-1<length(detection)
                    detection_Epoch(t_new(b)+epochStart*fs:t_new(b)+epochEnd*fs-1)=detection(t_new(b)+epochStart*fs:t_new(b)+epochEnd*fs-1);
                    spstartfind=spistart_new(find((spistart_new>=(t_new(b)+epochStart*fs) & (spistart_new<t_new(b)+epochEnd*fs))));
                    spendfind=spiend_new(find((spistart_new>(t_new(b)+epochStart*fs) & (spistart_new<t_new(b)+epochEnd*fs))));
                    spistart_Epoch=[spistart_Epoch spstartfind];
                    spiend_Epoch=[spiend_Epoch spendfind];
                end
            end
            spistart_new=spistart_Epoch;
            spiend_new=spiend_Epoch;
            detection = zeros(size(Data));
            spAll=0;
            for k = 1:length(spistart_new)
                detection(spistart_new(k):spiend_new(k)) = 1;
                spAll=spAll+1;
            end
        end
        
        %%% Find spindles happend during a specified state and state transitions %%%
        spState=0;
        spTransWtoN=0;
        spTransNtoW=0;
        spTransNtoR=0;
        spTransRtoN=0;
        spTransRtoW=0;
        spTransWtoR=0;
        spStatePos=[];
        spTransWtoNPos=[];
        spTransNtoWPos=[];
        spTransNtoRPos=[];
        spTransRtoNPos=[];
        spTransRtoWPos=[];
        spTransWtoRPos=[];
        spiAmp=[];
        spistart_State=[];
        spiend_State=[];
        spiAmp_State=[];
        for k = 1:length(spistart_new)
            spiAmp(k) = max(Transformed_Data(spistart_new(k):spiend_new(k)));
            if convScore(spistart_new(k))==spstate || convScore(spiend_new(k))==spstate % find spindles only in a specified state
                detectionState(spistart_new(k):spiend_new(k)) = 1;
                spState=spState+1;
                spStatePos=[spStatePos k];
                if convScore(spistart_new(k))==wake && convScore(spiend_new(k))==nrem
                    spTransWtoN=spTransWtoN+1;
                    spTransWtoNPos=[spTransWtoNPos k];
                elseif convScore(spistart_new(k))==nrem && convScore(spiend_new(k))==wake
                    spTransNtoW=spTransNtoW+1;
                    spTransNtoWPos=[spTransNtoWPos k];
                elseif convScore(spistart_new(k))==nrem && convScore(spiend_new(k))==rem
                    spTransNtoR=spTransNtoR+1;
                    spTransNtoRPos=[spTransNtoRPos k];
                elseif convScore(spistart_new(k))==rem && convScore(spiend_new(k))==wake
                    spTransRtoW=spTransRtoW+1;
                    spTransRtoWPos=[spTransRtoWPos k];
                elseif convScore(spistart_new(k))==rem && convScore(spiend_new(k))==nrem
                    spTransRtoN=spTransRtoN+1;
                    spTransRtoNPos=[spTransRtoNPos k];
                elseif convScore(spistart_new(k))==wake && convScore(spiend_new(k))==rem
                    spTransWtoR=spTransWtoR+1;
                    spTransWtoRPos=[spTransWtoRPos k];
                end
            end
        end
        spiAmp_State=spiAmp(spStatePos);
        spistart_State=spistart_new(spStatePos);
        spiend_State=spiend_new(spStatePos);
        
        duration_State=[];
        if ~isempty(spiend_State)&& ~isempty(spistart_State)
            duration_State=(spiend_State-spistart_State);
        else
            disp(['No spindle detected in Block#',num2str(rep)])
            continue
        end
        
        % Total_Spindles = spAll;
        % aveDurationAll=mean(duration)/fs;
        
        % switch spindleState
        %     case 'WAKE'
        %         Wake_Spindles = spState
        %         aveDurationWake=mean(duration_State)/fs
        %     case 'NREM'
        %         NREM_Spindles = spState
        %         aveDurationNREM=mean(duration_State)/fs
        %     case 'REM'
        %         REM_Spindles = spState
        %         aveDurationREM=mean(duration_State)/fs
        % end
        
        time = (1:length(detection))./fs;
        time = time';
        
        %%% Determine spindle frequency
        spiHz=[];
        for n = 1:length(spistart_new)
            [PSD(n,:), Freq] = pspectrum(BandFiltered_Data(spistart_new(n):spiend_new(n)),fs);
            spiindex = find(Freq>=11 & Freq<=15);
            [M,I] = max(PSD(n,spiindex));
            spiHz(n) = Freq(spiindex(1)+I-1);
        end        
        spiHz_State=spiHz(spStatePos);
  
        
        %%%%%%% Save results and parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        Results.Total_Spindle=spAll;
        Results.TotalRecordingTimeSec=length(convScore)/fs;
        Results.Avg_SpindleDuration_All=mean(duration)/fs;
        Results.Med_SpindleDuration_All=median(duration)/fs;
        Results.SD_SpindleDuration_All=std(duration)/fs;
        Results.SpindleDuration_All=duration./fs;
        Results.SpindleAmplitude_All=spiAmp;
        Results.SpindleHz_All=spiHz;
        Results.SpindleStart_All=spistart_new;
        Results.SpindleEnd_All=spiend_new;
        
        Summary.Total_Spindle(rep)=spAll;
        Summary.TotalRecordingTimeSec(rep)=length(convScore)/fs;
        Summary.Avg_SpindleDuration_All(rep)=mean(duration)/fs;
        Summary.Med_SpindleDuration_All(rep)=median(duration)/fs;
        Summary.SD_SpindleDuration_All(rep)=std(duration)/fs;
        Summary.SpindleDuration_All(rep)=NaN;
        Summary.SpindleAmplitude_All(rep)=NaN;
        Summary.SpindleHz_All(rep)=NaN;
        Summary.SpindleStart_All(rep)=NaN;
        Summary.SpindleEnd_All(rep)=NaN;
        switch spindleState
            case 'WAKE'
                Results.Wake_Spindle=spState;
                Results.TotalWakeTimeSec=length(find(convScore==wake))/fs;
                Results.Avg_SpindleDuration_Wake=mean(duration_State)/fs;
                Results.Med_SpindleDuration_Wake=median(duration_State)/fs;
                Results.SD_SpindleDuration_Wake=std(duration_State)/fs;
                Results.Avg_SpindleAmplitude_Wake=mean(spiAmp_State);
                Results.Med_SpindleAmplitude_Wake=median(spiAmp_State);
                Results.SD_SpindleAmplitude_Wake=std(spiAmp_State);
                Results.Avg_NormSpindleAmplitude_Wake=mean(spiAmp_State./upper_threshold);
                Results.Med_NormSpindleAmplitude_Wake=median(spiAmp_State./upper_threshold);
                Results.SD_NormSpindleAmplitude_Wake=std(spiAmp_State./upper_threshold);
                Results.Avg_SpindleHz_Wake=mean(spiHz_State);
                Results.Med_SpindleHz_Wake=median(spiHz_State);
                Results.SD_SpindleHz_Wake=std(spiHz_State);
                Results.SpindleDuration_Wake=duration_State./fs;
                Results.SpindleAmplitude_Wake=spiAmp_State;
                Results.SpindleHz_Wake=spiHz_State;
                Results.SpindleStart_Wake=spistart_State;
                Results.SpindleEnd_Wake=spiend_State;
                Results.SpindlePos_Wake=spStatePos;
                
                Summary.Wake_Spindle(rep)=spState;
                Summary.TotalWakeTimeSec(rep)=length(find(convScore==wake))/fs;
                Summary.Avg_SpindleDuration_Wake(rep)=mean(duration_State)/fs;
                Summary.Med_SpindleDuration_Wake(rep)=median(duration_State)/fs;
                Summary.SD_SpindleDuration_Wake(rep)=std(duration_State)/fs;
                Summary.Avg_SpindleAmplitude_Wake(rep)=mean(spiAmp_State);
                Summary.Med_SpindleAmplitude_Wake(rep)=median(spiAmp_State);
                Summary.SD_SpindleAmplitude_Wake(rep)=std(spiAmp_State);
                Summary.Avg_NormSpindleAmplitude_Wake(rep)=mean(spiAmp_State./upper_threshold);
                Summary.Med_NormSpindleAmplitude_Wake(rep)=median(spiAmp_State./upper_threshold);
                Summary.SD_NormSpindleAmplitude_Wake(rep)=std(spiAmp_State./upper_threshold);
                Summary.Avg_SpindleHz_Wake(rep)=mean(spiHz_State);
                Summary.Med_SpindleHz_Wake(rep)=median(spiHz_State);
                Summary.SD_SpindleHz_Wake(rep)=std(spiHz_State);
                Summary.SpindleDuration_Wake(rep)=NaN;
                Summary.SpindleAmplitude_Wake(rep)=NaN;
                Summary.SpindleHz_Wake(rep)=NaN;
                Summary.SpindleStart_Wake(rep)=NaN;
                Summary.SpindleEnd_Wake(rep)=NaN;
            case 'NREM'
                Results.NREM_Spindle=spState;
                Results.TotalNREMTimeSec=length(find(convScore==nrem))/fs;
                Results.Avg_SpindleDuration_NREM=mean(duration_State)/fs;
                Results.Med_SpindleDuration_NREM=median(duration_State)/fs;
                Results.SD_SpindleDuration_NREM=std(duration_State)/fs;
                Results.Avg_SpindleAmplitude_NREM=mean(spiAmp_State);
                Results.Med_SpindleAmplitude_NREM=median(spiAmp_State);
                Results.SD_SpindleAmplitude_NREM=std(spiAmp_State);
                Results.Avg_NormSpindleAmplitude_NREM=mean(spiAmp_State./upper_threshold);
                Results.Med_NormSpindleAmplitude_NREM=median(spiAmp_State./upper_threshold);
                Results.SD_NormSpindleAmplitude_NREM=std(spiAmp_State./upper_threshold);
                Results.Avg_SpindleHz_NREM=mean(spiHz_State);
                Results.Med_SpindleHz_NREM=median(spiHz_State);
                Results.SD_SpindleHz_NREM=std(spiHz_State);
                Results.SpindleDuration_NREM=duration_State./fs;
                Results.SpindleAmplitude_NREM=spiAmp_State;
                Results.SpindleHz_NREM=spiHz_State;
                Results.SpindleStart_NREM=spistart_State;
                Results.SpindleEnd_NREM=spiend_State;
                Results.SpindlePos_NREM=spStatePos;
                
                Summary.NREM_Spindle(rep)=spState;
                Summary.TotalNREMTimeSec(rep)=length(find(convScore==nrem))/fs;
                Summary.Avg_SpindleDuration_NREM(rep)=mean(duration_State)/fs;
                Summary.Med_SpindleDuration_NREM(rep)=median(duration_State)/fs;
                Summary.SD_SpindleDuration_NREM(rep)=std(duration_State)/fs;
                Summary.Avg_SpindleAmplitude_NREM(rep)=mean(spiAmp_State);
                Summary.Med_SpindleAmplitude_NREM(rep)=median(spiAmp_State);
                Summary.SD_SpindleAmplitude_NREM(rep)=std(spiAmp_State);
                Summary.Avg_NormSpindleAmplitude_NREM(rep)=mean(spiAmp_State./upper_threshold);
                Summary.Med_NormSpindleAmplitude_NREM(rep)=median(spiAmp_State./upper_threshold);
                Summary.SD_NormSpindleAmplitude_NREM(rep)=std(spiAmp_State./upper_threshold);
                Summary.Avg_SpindleHz_NREM(rep)=mean(spiHz_State);
                Summary.Med_SpindleHz_NREM(rep)=median(spiHz_State);
                Summary.SD_SpindleHz_NREM(rep)=std(spiHz_State);
                Summary.SpindleDuration_NREM(rep)=NaN;
                Summary.SpindleAmplitude_NREM(rep)=NaN;
                Summary.SpindleHz_NREM(rep)=NaN;
                Summary.SpindleStart_NREM(rep)=NaN;
                Summary.SpindleEnd_NREM(rep)=NaN;
            case 'REM'
                Results.REM_Spindle=spState;
                Results.TotalREMTimeSec=length(find(convScore==rem))/fs;
                Results.Avg_SpindleDuration_REM=mean(duration_State)/fs;
                Results.Med_SpindleDuration_REM=median(duration_State)/fs;
                Results.SD_SpindleDuration_REM=std(duration_State)/fs;
                Results.Avg_SpindleAmplitude_REM=mean(spiAmp_State);
                Results.Med_SpindleAmplitude_REM=median(spiAmp_State);
                Results.SD_SpindleAmplitude_REM=std(spiAmp_State);
                Results.Avg_NormSpindleAmplitude_REM=mean(spiAmp_State./upper_threshold);
                Results.Med_NormSpindleAmplitude_REM=median(spiAmp_State./upper_threshold);
                Results.SD_NormSpindleAmplitude_REM=std(spiAmp_State./upper_threshold);
                Results.Avg_SpindleHz_REM=mean(spiHz_State);
                Results.Med_SpindleHz_REM=median(spiHz_State);
                Results.SD_SpindleHz_REM=std(spiHz_State);
                Results.SpindleDuration_REM=duration_State./fs;
                Results.SpindleAmplitude_REM=spiAmp_State;
                Results.SpindleHz_REM=spiHz_State;
                Results.SpindleStart_REM=spistart_State;
                Results.SpindleEnd_REM=spiend_State;
                Results.SpindlePos_REM=spStatePos;
                
                Summary.REM_Spindle(rep)=spState;
                Summary.TotalREMTimeSec(rep)=length(find(convScore==rem))/fs;
                Summary.Avg_SpindleDuration_REM(rep)=mean(duration_State)/fs;
                Summary.Med_SpindleDuration_REM(rep)=median(duration_State)/fs;
                Summary.SD_SpindleDuration_REM(rep)=std(duration_State)/fs;
                Summary.Avg_SpindleAmplitude_REM(rep)=mean(spiAmp_State);
                Summary.Med_SpindleAmplitude_REM(rep)=median(spiAmp_State);
                Summary.SD_SpindleAmplitude_REM(rep)=std(spiAmp_State);
                Summary.Avg_NormSpindleAmplitude_REM(rep)=mean(spiAmp_State./upper_threshold);
                Summary.Med_NormSpindleAmplitude_REM(rep)=median(spiAmp_State./upper_threshold);
                Summary.SD_NormSpindleAmplitude_REM(rep)=std(spiAmp_State./upper_threshold);
                Summary.Avg_SpindleHz_REM(rep)=mean(spiHz_State);
                Summary.Med_SpindleHz_REM(rep)=median(spiHz_State);
                Summary.SD_SpindleHz_REM(rep)=std(spiHz_State);
                Summary.SpindleDuration_REM(rep)=NaN;
                Summary.SpindleAmplitude_REM(rep)=NaN;
                Summary.SpindleHz_REM(rep)=NaN;
                Summary.SpindleStart_REM(rep)=NaN;
                Summary.SpindleEnd_REM(rep)=NaN;
        end
        Results.SpindlesAt_WAKEtoNREM=spTransWtoN;
        Results.SpindlesAt_NREMtoWAKE=spTransNtoW;
        Results.SpindlesAt_NREMtoREM=spTransNtoR;
        Results.SpindlesAt_REMtoWAKE=spTransRtoW;
        Results.SpindlesAt_REMtoNREM=spTransRtoN;
        Results.SpindlesAt_WAKEtoREM=spTransWtoR;
        Results.SpPositionAt_WAKEtoNREM=spTransWtoNPos;
        Results.SpPositionAt_NREMtoWAKE=spTransNtoWPos;
        Results.SpPositionAt_NREMtoREM=spTransNtoRPos;
        Results.SpPositionAt_REMtoWAKE=spTransRtoWPos;
        Results.SpPositionAt_REMtoNREM=spTransRtoNPos;
        Results.SpPositionAt_WAKEtoREM=spTransWtoRPos;
        
        Summary.SpindlesAt_WAKEtoNREM(rep)=spTransWtoN;
        Summary.SpindlesAt_NREMtoWAKE(rep)=spTransNtoW;
        Summary.SpindlesAt_NREMtoREM(rep)=spTransNtoR;
        Summary.SpindlesAt_REMtoWAKE(rep)=spTransRtoW;
        Summary.SpindlesAt_REMtoNREM(rep)=spTransRtoN;
        Summary.SpindlesAt_WAKEtoREM(rep)=spTransWtoR;
        if saveBigData==1
            Results.Transformed_Data=Transformed_Data;
            Results.BandFiltered_Data=BandFiltered_Data;
            Results.Data=Data;
        end
        Results.Lower_threshold=lower_threshold;
        Results.Upper_threshold=upper_threshold;
        Results.SleepScore=convScore;
        Results.LaserOn=laserOn;
        Results.TotalNumLaserOn=numLaserOnAll;
        Results.WakeNumLaserOn=numLaserOnWake;
        Results.NREMNumLaserOn=numLaserOnNREM;
        Results.REMNumLaserOn=numLaserOnREM;
        Results.Parameters.ScriptVersion=version;
        Results.Parameters.filename=filename;
        Results.Parameters.EEG_channel=channel;
        Results.Parameters.EEG_freq=fs;
        Results.Parameters.filetype = filetype;
        Results.Parameters.scoreFileExt = scoreFileExt;
        Results.Parameters.scoreEpoch = scoreEpoch;
        Results.Parameters.wake=wake;
        Results.Parameters.nrem=nrem;
        Results.Parameters.rem=rem;
        Results.Parameters.LaserDuration=laserDur;
        Results.Parameters.StartTime=startTime;
        Results.Parameters.EndTime=endTime;
        Results.Parameters.spindleState=spindleState;
        Results.Parameters.ThresholdMethod=method;
        Results.Parameters.SpindleIntervel=spindleInterval;
        Results.Parameters.ThresholdSettingState=threshState;
        Results.Parameters.Lower_threshRatio=lower_threshRatio;
        Results.Parameters.Upper_threshRatio=upper_threshRatio;
        Results.Parameters.ExclLaserPeriodFromThresh=exclLaserPeriod;
        Results.Parameters.Min_SpindleDuration=lo_duration;
        Results.Parameters.Max_SpindleDuration=hi_duration;
        Results.Parameters.Smoothing=smoothing;
        Results.Parameters.alphaForExpSmoothing=alpha;
        Results.Parameters.RMSWindowSetting=rmsWindow;
        Results.Parameters.Use_subEpoch=subEpoch;
        Results.Parameters.subEpochStart=epochStart;
        Results.Parameters.subEpochEnd=epochEnd;
        Results.Parameters.AmpCutoffFromThresh=ampCutoff;
        Results.Parameters.SpindleHzParam='pspectrum, 10-20Hz';
        
        Summary.Lower_threshold(rep)=lower_threshold;
        Summary.Upper_threshold(rep)=upper_threshold;
        Summary.SleepScore(rep)=NaN;
        Summary.LaserOn(rep)=NaN;
        Summary.TotalNumLaserOn(rep)=numLaserOnAll;
        Summary.WakeNumLaserOn(rep)=numLaserOnWake;
        Summary.NREMNumLaserOn(rep)=numLaserOnNREM;
        Summary.REMNumLaserOn(rep)=numLaserOnREM;
        Summary.Filenames{rep}=filename;
        Summary.ScriptVersion=version;
        
        if subEpoch==1
            savename=['SubEpochStart',num2str(epochStart),'End',num2str(epochEnd),'_',spindleState,threshState,'_',filename,'E',num2str(channel),'_',num2str(startTime/3600),'-',num2str(endTime/3600),'h'];%ISI',num2str(spindleInterval),'Up', num2str(upper_threshRatio),'Lo',num2str(lower_threshRatio)];
        else
            savename=[spindleState,threshState,'_',filename,'E',num2str(channel),'_',num2str(startTime/3600),'-',num2str(endTime/3600),'h'];%ISI',num2str(spindleInterval),'Up', num2str(upper_threshRatio),'Lo',num2str(lower_threshRatio)];
        end
        
        save(['SpindleResults_', savename,'.mat'],'Results') % Save results and parameters used
        
        %%% Spindle Duration Histogram %%%
        h(1)=figure;
        bins = 0:0.25:10;
        hist(duration_State/fs, bins);
        xlabel('Duration (s)')
        ylabel('Frequency (#)')
        xlim([0 10]);
        % ylim([0 35]);
        title(['SpindleDur_', savename],'Interpreter', 'none')
        med_SpDur = median(duration_State/fs);
        ave_SpDur = mean(duration_State/fs);
        saveas(h(1),['SpindleDur_', savename,'.fig'])
        
        %%% Spindle Amplitude Histogram (raw, based on transformed data) %%%
        h(2)=figure;
        bins = min(spiAmp_State)*0.5:min(spiAmp_State)*0.1:max(spiAmp_State*1.5);
        hist(spiAmp_State,bins);
        xlabel('Amplitude (AU)')
        ylabel('Frequency (#)')
        % xlim([min(spiAmp_State)*0.8 max(spiAmp_State)*1.2]);
        % ylim([0 350]);
        title(['SpindleAmp_', savename],'Interpreter', 'none')
        med_spiAmp = median(spiAmp_State);
        ave_spiAmp = mean(spiAmp_State);
        saveas(h(2),['SpindleAmp_', savename,'.fig'])
        
        %%% Spindle Frequency Histogram %%%
        h(3)=figure;
        bins = 5:.5:20;
        hist(spiHz_State,bins);
        xlabel('Frequency (Hz)')
        ylabel('Frequency (#)')
        xlim([5 20]);
        % ylim([0 350]);
        title(['SpindleHz_', savename],'Interpreter', 'none')
        med_spiHz = median(spiHz_State);
        ave_spiHz = mean(spiHz_State);
        saveas(h(3),['SpindleHz_', savename,'.fig'])
        
        %%% Normalized Spindle Amplitude Histogram (divided by upper threshold) %%%
        h(4)=figure;
        normDivSpiAmp=spiAmp_State./upper_threshold;
        bins = min(normDivSpiAmp)*0.5:min(normDivSpiAmp)*0.1:max(normDivSpiAmp)*1.5;
        hist(normDivSpiAmp,bins);
        xlabel('Amplitude (AU)')
        ylabel('Frequency (#)')
        % xlim([min(normDivSpiAmp)*0.8 max(normDivSpiAmp)*1.2]);
        % ylim([0 500]);
        title(['NormDivSpindleAmp_', savename],'Interpreter', 'none')
        med_spiAmp = median(normDivSpiAmp);
        ave_spiAmp = mean(normDivSpiAmp);
        saveas(h(4),['NormDivSpindleAmp_', savename,'.fig'])
        
        close(h)
        
        %     %%% Plot a figure of detected spindles and data(bandpass and rectified etc.. see nested functions below) %%%
        %     if plotFigure==1 && numblock==1
        %         uifig
        %     elseif plotFigure==1 && numblock>1 % spindle figure will not be plotted if multiple blocks are analyzed from one file.
        %         disp('Spindle figure cannot be plotted in multiblock mode')
        %     end
    end % End of blockwise analysis
    if subEpoch==1
        savename2=['SubEpochStart',num2str(epochStart),'End',num2str(epochEnd),'_',spindleState,threshState,'_',filename,'E',num2str(channel),'_',num2str(startTimeAll/3600),'-',num2str(endTimeAll/3600),'h',num2str(numblock),'blkISI',num2str(spindleInterval),'Up', num2str(upper_threshRatio),'Lo',num2str(lower_threshRatio)];
    else
        savename2=[spindleState,threshState,'_',filename,'E',num2str(channel),'_',num2str(startTimeAll/3600),'-',num2str(endTimeAll/3600),'h',num2str(numblock),'blkISI',num2str(spindleInterval),'Up', num2str(upper_threshRatio),'Lo',num2str(lower_threshRatio)];
    end
    save(['SummarySpResults_', savename2,'.mat'],'Summary') % Save summary results of all blocks for quick review
    Summary
    clear Results Summary DataAll Data useTransformed_Data Transformed_DataAll Transformed_Data BandFiltered_DataAll BandFiltered_Data convScoreAll convScore detection detectionState datader posder 
end

% %%%%%% Function to generate a figure to scroll through detected spindles and data(bandpass and rectified) %%%%%%
%     function uifig
%         global dx
%         f=figure;
%         if laserDur>0
%             nfig=7;
%         else
%             nfig=6;
%         end
%
%         ax(1) = subplot(nfig,1,1);
%         pl(1)=plot(time,Transformed_Data);
%         xlim([0 figwindow]);
%         ylim([0 (3*upper_threshold)]);
%         line([0 max(time)],[lower_threshold lower_threshold],'color','r');
%         line([0 max(time)],[upper_threshold upper_threshold],'color','r');
%         set(gca, 'XMinorTick','on');
%         ylabel('Transformed')
%         title([spindleState,' Spindle  ',filename,'EEG',num2str(channel),' ',num2str(startTime/3600),'-',num2str(endTime/3600),'hr'],'Interpreter', 'none')
%
%         ax(2) = subplot(nfig,1,2);
%         pl(2)=plot(time,BandFiltered_Data);
%         xlim([0 figwindow]);
%         ylim([-200 200]);
%         set(gca, 'XMinorTick','on');
%         ylabel('Bandfiltered')
%
%         ax(3) = subplot(nfig,1,3);
%         pl(3)=plot(time,Data);
%         xlim([0 figwindow]);
%         ylim([-400 400]);
%         set(gca, 'XMinorTick','on');
%         ylabel('RawData')
%
%         ax(4)= subplot(nfig,1,4);
%         pl(4)=plot(time, detection);
%         xlim([0 figwindow]);
%         ylim([0 1.25]);
%         set(gca, 'XMinorTick','on');
%         ylabel('Auto score all')
%
%         ax(5)= subplot(nfig,1,5);
%         pl(5)=plot(time, detectionState);
%         xlim([0 figwindow]);
%         ylim([0 1.25]);
%         set(gca, 'XMinorTick','on');
%         ylabel(['Auto score ',spindleState])
%
%         ax(6)=subplot(nfig,1,6);
%         pl(6)=plot(time, convScore);
%         xlim([0 figwindow]);
%         ylim([0 4]);
%         ylimit=4;
%         set(gca, 'YTick', [0 1 2 3 4],'XMinorTick','on');
%         textID={'WAKE' 'NREM' 'REM'};
%         numID=[wake nrem rem];
%         for id=1:3
%             newTextID{numID(id)}=textID{id};
%         end
%         set(gca, 'YTickLabel', {'', newTextID{1}, newTextID{2}, newTextID{3}, ''});
%         ylabel('Sleep score')
%
%         if laserDur>0
%             ax(7)= subplot(nfig,1,7);
%             pl(7)=plot(time, laserOn);
%             xlim([0 figwindow]);
%             ylim([0 1.25]);
%             ylimit=1.25;
%             set(gca, 'YTick', [0 1]);
%             textLabel={'Off' 'On'};
%             set(gca, 'YTickLabel', {textLabel{1}, textLabel{2}},'XMinorTick','on');
%             ylabel('Laser on')
%         end
%
%         dx = figwindow*0.85;
%         a=gca;
%         %%%%% Set appropriate axis limits and settings set(gcf,'doublebuffer','on'); % This avoids flickering when updating the axis
%         set(a,'xlim',[0 figwindow]);
%         set(a,'ylim',[0 ylimit]);
%         %%%%% Generate constants for use in uicontrol initialization
%         pos=get(a,'position');
%         Newpos=[pos(1) pos(2)-0.1 pos(3) 0.05];
%         % This will create a slider which is just underneath the axis % but still leaves room for the axis labels above the slider
%         xmax=max(time);
%         %%%%% Creating Uicontrol
%         sld=uicontrol('Style','slider',...
%             'Units','normalized','Position',Newpos,...
%             'Min',0,'Max',xmax-dx,'SliderStep',[1/(xmax/dx),1/(xmax/dx)],'Callback',{@sliderCallback,ax});
%         uiwait(f);
%     end
%
% % Setting up callback string to modify XLim of axis (gca)
% % based on the position of the slider (gcbo)
%     function sliderCallback(hObject,eventdata,ax)
%         global dx
%         set(ax,'Xlim',get(gcbo,'Value')+[figwindow*-0.15 dx],'XMinorTick','on')
%     end

end