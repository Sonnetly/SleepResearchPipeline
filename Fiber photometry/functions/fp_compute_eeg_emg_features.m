function features = fp_compute_eeg_emg_features(eeg_res, emg_res, fs)
%FP_COMPUTE_EEG_EMG_FEATURES Compute spectrogram, filtered EMG, and theta/delta.

    notch_design = designfilt('bandstopiir', 'FilterOrder', 2, ...
        'HalfPowerFrequency1', 59, 'HalfPowerFrequency2', 61, ...
        'DesignMethod', 'butter', 'SampleRate', fs);

    eeg_notched = filtfilt(notch_design, eeg_res);
    [b_eeg, a_eeg] = butter(4, [0.5 50] / (fs / 2), 'bandpass');
    eeg_filtered = filtfilt(b_eeg, a_eeg, eeg_notched);

    window = 8 * fs;
    noverlap = window / 2;
    nfft = 2048;
    [s, f, t_spec, p] = spectrogram(eeg_filtered, window, noverlap, nfft, fs);
    p = abs(p);

    emg_notched = filtfilt(notch_design, emg_res);
    [b_emg, a_emg] = butter(4, [65 100] / (fs / 2), 'bandpass');
    emg_filtered = filtfilt(b_emg, a_emg, emg_notched);
    t_signal = (0:length(emg_filtered) - 1) / fs;

    delta_idx = f >= 0.5 & f <= 4;
    theta_idx = f >= 4 & f <= 8;
    delta_power = mean(p(delta_idx, :), 1);
    theta_power = mean(p(theta_idx, :), 1);
    td_ratio = theta_power ./ delta_power;
    td_ratio_smooth = smooth(td_ratio, 10);

    features.eeg_filtered = eeg_filtered;
    features.emg_filtered = emg_filtered;
    features.t_signal = t_signal;
    features.s = s;
    features.f = f;
    features.t_spec = t_spec;
    features.p = p;
    features.td_ratio = td_ratio;
    features.td_ratio_smooth = td_ratio_smooth;
end
