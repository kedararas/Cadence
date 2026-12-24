function [L, arr] = cadence_metric_labels()
%CADENCE_METRIC_LABELS  Master list of per-recording summary metrics.
%
%   L = cadence_metric_labels()  ->  N x 3 cell {name, label, description}
%   [L, arr] = cadence_metric_labels()  ->  arr = names of the metrics only an
%   ARRHYTHMIA recording has (wavefront / rotor dynamics, beat CV); summaries of
%   paced recordings leave them out.
%
%   name   : valid MATLAB identifier used as a table variable / struct field
%   label  : spreadsheet column header (unit in square brackets)
%   desc   : how the number is obtained from the *-metrics ep_metrics struct
%
%   Every value is the MEDIAN over finite pixels of the masked (slot 1)
%   map, unless the description says "scalar".  Labels that were already
%   used by the previous Python summary (extract_medians.py) are kept
%   verbatim so downstream scripts keep working:
%     Activation time (V) [ms], APD (V) [ms], Repolarization time (V) [ms],
%     AP rise time (V) [ms], Voltage-Ca delay [ms], Ca transient duration [ms],
%     Ca decay time [ms], Ca rise time [ms], Ca decay tau [ms],
%     Dominant frequency (V) [Hz], Regularity index (V), Organization index (V),
%     APD spatial gradient (V), APD restitution slope (V),
%     APD alternans ratio (V), AP amplitude ratio (V), Alternans phase (V).

    V  = 'voltage camera (CAM1)';
    Ca = 'calcium camera (CAM2)';
    L = { ...
    % ---- voltage ------------------------------------------------------------
    'act_time_v',        'Activation time (V) [ms]',             ['act_times: LAT at 50% upstroke of the ensemble beat, ' V];
    'rep_time_v',        'Repolarization time (V) [ms]',         'rep_data: time of 80% repolarization from window start';
    'ap_rise_v',         'AP rise time (V) [ms]',                'ap_rise_times: 20% -> 90% upstroke time';
    'apd_v',             'APD (V) [ms]',                         'apd_data: APD80 (repolarization minus activation)';
    'apd50_v',           'APD50 (V) [ms]',                       'apd50_data: APD at 50% repolarization, same engine as APD80 (computed on the fly from CAM1_average if the field is absent)';
    'cv_v',              'Conduction velocity (V) [cm/s]',       'local_cv{1,1}: inverse-gradient local CV map saved by Feature Extraction, interior only (8 px erosion, as in Signal Analysis)';
    'cv_polyfit_v',      'Conduction velocity polyfit (V) [cm/s]', 'conduction_velocity(act map, ''polyfit'') recomputed from the saved activation map, interior only (the Conduction Velocity module default engine)';
    % ---- calcium ------------------------------------------------------------
    'vc_delay',          'Voltage-Ca delay [ms]',                ['vc_delay: Ca activation minus Vm activation (signed), ' Ca];
    'ca_decay_ca',       'Ca decay time [ms]',                   'ca_rep_data: time of 80% decay from window start';
    'catd_ca',           'Ca transient duration [ms]',           'ca_data: CaTD80';
    'catd50_ca',         'CaTD50 (Ca) [ms]',                     'ca50_data: Ca transient duration at 50% decay (computed on the fly from CAM2_average if the field is absent)';
    'ca_tau_ca',         'Ca decay tau [ms]',                    'ca_tau{1}: single-exponential decay constant fitted 90% -> 20%';
    'ca_tau_1e_ca',      'Ca decay tau 1/e [ms]',                'ca_tau{6}: model-free time from peak to 1/e of amplitude';
    'ca_rise_ca',        'Ca rise time [ms]',                    'ca_rise_times: 20% -> 90% upstroke time';
    % ---- voltage spectral --------------------------------------------------
    'df_v',              'Dominant frequency (V) [Hz]',          'complexity_data{1,1}{1}: pixel-wise dominant frequency';
    'ri_v',              'Regularity index (V)',                 'complexity_data{1,1}{2}: regularity index (0..1)';
    'oi_v',              'Organization index (V)',               'complexity_data{1,1}{3}: organization index (0..1)';
    % ---- voltage alternans -------------------------------------------------
    'apd_alt_ratio_v',   'APD alternans ratio, auto level (V)',  'substrate.alt_ratio_map: |APD odd-even| / mean APD at the automatically chosen level (apd_level_v), which can differ between recordings; use the APD50 / APD80 columns to compare recordings';
    'apd80_alt_ratio_v', 'APD80 alternans ratio map (V)',        'analyzeAPAlternans APD80_ratio_map';
    'apd50_alt_ratio_v', 'APD50 alternans ratio (V)',            'analyzeAPAlternans APD50_ratio_map: |APD50 odd-even| / mean APD50';
    'amp_alt_ratio_v',   'AP amplitude ratio (V)',               'analyzeAPAlternans amp_ratio_map: |amplitude odd-even| / mean amplitude';
    'dvdt_alt_ratio_v',  'dV/dt alternans ratio (V)',            'analyzeAPAlternans dvdt_ratio_map';
    'sai_v',             'Spectral alternans index (V)',         'analyzeAPAlternans spectral_map: power at 0.5 cycles/beat of the per-beat APD series';
    'alt_phase_v',       'Alternans phase (V)',                  'substrate.phase_map: +1 odd longer, -1 even longer (median over pixels)';
    'alt_sig_frac_v',    'Alternans significant fraction (V)',   'scalar: fraction of tissue pixels with APD80 ratio > 0.10 and paired-t p < 0.05';
    'concordance_v',     'Concordance ratio, auto level (V)',    'scalar substrate.concordance_ratio at the automatically chosen level (apd_level_v), which can differ between recordings: fraction of significant pixels in the majority phase (< 0.80 = discordant; 1 also when no pixel is significant)';
    'apd_gradient_v',    'APD spatial gradient, auto level (V)', 'substrate.gradient_mag: Sobel gradient of the mean APD map at apd_level_v (ms/px)';
    'apd_disp_v',        'APD dispersion, auto level (V) [ms]',  'scalar substrate.apd_disp_global: SD of the beat-mean APD map at apd_level_v over pixels with a valid alternans estimate';
    'apd_level_v',       'APD level chosen automatically (V) [%]', 'substrate.apd_level: the level behind every "auto level" column, the restitution slope, the Ca-AP coupling and the risk score';
    'apd50_conc_v',      'APD50 concordance ratio (V)',          'alternans concordance at APD50 in every recording: fraction of pixels with APD50 alternans > 15% that share the majority phase (< 0.80 = discordant); empty when no pixel reaches 15%';
    'apd50_alt_frac_v',  'APD50 alternans fraction > 15% (V)',   'fraction of the mapped APD50 alternans pixels with |odd-even| > 15% of the mean APD50';
    'apd50_alt_cov_v',   'APD50 alternans coverage (V)',         'pixels with an APD50 alternans value / pixels with an activation time; low = the APD50 columns describe only part of the tissue';
    'apd50_disp_v',      'APD50 spatial dispersion (V) [ms]',    'SD of the beat-mean APD50 map over pixels with a valid APD50 alternans estimate';
    'apd80_conc_v',      'APD80 concordance ratio (V)',          'alternans concordance at APD80 in every recording: fraction of pixels with APD80 alternans > 15% that share the majority phase (< 0.80 = discordant); empty when no pixel reaches 15%';
    'apd80_alt_frac_v',  'APD80 alternans fraction > 15% (V)',   'fraction of the mapped APD80 alternans pixels with |odd-even| > 15% of the mean APD80';
    'apd80_alt_cov_v',   'APD80 alternans coverage (V)',         'pixels with an APD80 alternans value / pixels with an activation time; low = the APD80 columns describe only part of the tissue';
    'apd80_disp_v',      'APD80 spatial dispersion (V) [ms]',    'SD of the beat-mean APD80 map over pixels with a valid APD80 alternans estimate';
    'restitution_v',     'APD restitution slope (V)',            'substrate.restitution_map: local dAPD/dDI from odd/even beat pairs';
    % ---- calcium alternans -------------------------------------------------
    'ca_amp_alt_ratio',  'CaT amplitude alternans ratio (Ca)',   'analyzeCaTransientAlternans amp_ratio_map';
    'ca_d50_alt_ratio',  'CaTD50 alternans ratio (Ca)',          'analyzeCaTransientAlternans D50_ratio_map';
    'ca_d80_alt_ratio',  'CaTD80 alternans ratio (Ca)',          'analyzeCaTransientAlternans D80_ratio_map (check level coverage at fast pacing)';
    'ca_release_alt',    'Ca release alternans (Ca)',            'analyzeCaTransientAlternans release_alt_map: 1 - S/L (Wang 2014)';
    'ca_load_alt',       'Ca load alternans (Ca)',               'analyzeCaTransientAlternans load_alt_map: D/L (Wang 2014)';
    'ca_sai',            'Spectral alternans index (Ca)',        'analyzeCaTransientAlternans spectral_map';
    'ca_alt_sig_frac',   'Alternans significant fraction (Ca)',  'scalar: fraction of tissue pixels with CaT amplitude ratio > 0.10 and paired-t p < 0.05';
    'ca_alt_phase',      'Alternans phase (Ca)',                 'analyzeCaTransientAlternans phase_map (median over pixels)';
    'ca_ap_coupling',    'Ca-AP coupling r',                     'substrate.coupling_map: per-pixel Pearson r between per-beat Ca amplitude and APD';
    'ca_ap_inphase',     'Ca-AP in-phase fraction',              'scalar substrate.coupling_fraction';
    % ---- composite ---------------------------------------------------------
    'risk_map',          'Arrhythmia risk (composite)',          'substrate.risk_map (combined Vm + Ca substrate), median over pixels';
    'risk_global',       'Arrhythmia risk global',               'scalar substrate.risk_global';
    % ---- beat-windowed (per-beat maps from the alternans analysis, median over beats then pixels) ----
    'apd50_bw_v',        'APD50 (V, beat-windowed) [ms]',        'analyzeAPAlternans APD_beat at 50%: each beat in its own stimulus-to-stimulus window, LAT 50% upstroke to 50% repolarization, with amplitude measured from the beat window minimum (the ensemble APD uses the pre-activation diastolic median, so beat-windowed APDs run slightly longer: ~2 ms at APD50, ~4 ms at APD80 in the G1 cohort); per-pixel median over beats';
    'apd80_bw_v',        'APD80 (V, beat-windowed) [ms]',        'analyzeAPAlternans APD_beat at 80%';
    'ca_ttp_bw',         'Ca time-to-peak (beat-windowed) [ms]', 'analyzeCaTransientAlternans TTP_beat: beat trough (onset) to peak';
    'ca_d50_bw',         'Ca decay 50% from peak (beat-windowed) [ms]', 'analyzeCaTransientAlternans CaTD_beat at 50%: peak to 50% decay toward the beat''s own trough';
    'ca_d80_bw',         'Ca decay 80% from peak (beat-windowed) [ms]', 'analyzeCaTransientAlternans CaTD_beat at 80%';
    'catd50_bw',         'CaTD50 (beat-windowed) [ms]',          'TTP + decay-50 per beat and pixel: beat trough (Ca onset) to 50% decay. NOT the ensemble CaTD50 definition, which starts at the 50% upstroke: expect this to run ~12-13 ms longer';
    'catd80_bw',         'CaTD80 (beat-windowed) [ms]',          'TTP + decay-80 per beat and pixel: beat trough (Ca onset) to 80% decay. NOT the ensemble CaTD80 definition, which starts at the 50% upstroke: expect this to run ~12-15 ms longer';
    'ca_diast_bw',       'Ca diastolic level (beat-windowed)',   'analyzeCaTransientAlternans diastolic_beat: per-beat trough level in the conditioned signal units; rises when the transient does not relax within the cycle';
    'ca_ensemble_valid', 'Ca ensemble metrics valid (flag)',     'scalar: 1 when the ensemble-window Ca metrics pass every test: the app guard on the averaged beat (check_analysis_window: not wrapped, decay fraction >= 0.5), V-Ca delay >= 0, CaTD valid fraction >= 0.5, CaTD80 >= 15 ms, and within 50% of the beat-windowed CaTD80 when available; 0 = treat Ca decay time / CaTD / Ca rise / tau / V-Ca delay as invalid';
    'v_ensemble_valid',  'V ensemble metrics valid (flag)',      'scalar: 1 when the ensemble-window V metrics pass every test: the app guard on the averaged beat, APD valid fraction >= 0.5, APD80 >= 10 ms, and within 50% of the beat-windowed APD80 when available';
    % ---- arrhythmia dynamics (arrhythmia recordings, voltage camera) ---------
    % Rates are events per second of recording; lifespans in ms.
    'wf_per_frame_v',    'Wavefronts per frame (V)',             'wavefront_data: mean over frames of the number of segmented wavefronts >= 3 mm (count_wavefronts wf_count row 2)';
    'wf_rate_v',         'Wavefronts tracked per second (V)',    'scalar: tracked wavefronts (wf_dynamics.wf_size_duration rows) / recording duration';
    'wf_life_ms_v',      'Wavefront lifespan (V) [ms]',          'scalar: median lifespan of the tracked wavefronts (wf_size_duration column 5)';
    'wf_frac_rate_v',    'Wavefront fractionations per second (V)', 'scalar: wavefronts that ended by fragmenting (wf_fractionations) / duration';
    'wf_collision_rate_v','Wavefront collisions per second (V)', 'scalar: wavefronts that ended by merging (wf_collisions) / duration';
    'wf_expiry_rate_v',  'Wavefront terminations per second (V)', 'scalar: wavefronts that expired without fragmenting or merging (wf_blocks: block, or leaving the field) / duration';
    'wf_breakthrough_rate_v','Wavefront breakthroughs per second (V)', 'scalar: wavefronts born with no parent away from the field edge (wf_breakthroughs) / duration';
    'wf_reentry_rate_v', 'Reentrant wavefronts per second (V)',  'scalar: wavefronts flagged as reentry (wf_reentry; check_for_wf_reentry, unvalidated) / duration';
    'ps_per_frame_v',    'Phase singularities per frame (V)',    'rotor_data: mean over frames of the cleaned PS count (count_ps ps_count row 2)';
    'ps_rate_v',         'PS tracked per second (V)',            'scalar: tracked phase singularities (ps_dynamics.ps_info rows) / duration';
    'ps_life_ms_v',      'PS lifespan (V) [ms]',                 'scalar: median lifespan of all tracked PS (ps_info column 3)';
    'rotor_n_v',         'Stable rotors (V)',                    'scalar: PS tracks lasting >= 1.5 rotations (ps_dynamics.path rows), the stable rotors marked in Signal Analysis';
    'rotor_life_max_ms_v','Longest stable rotor (V) [ms]',       'scalar: longest stable-rotor lifespan';
    'rotor_frac_time_v', 'Time with a stable rotor (V)',         'scalar: fraction of frames with at least one stable-rotor PS (ps_dynamics.valid_ps)';
    'beat_cv_v',         'Beat interval CV (V, unpaced)',        'scalar: coefficient of variation of the beat-to-beat interval of the tissue-mean trace, used to classify unpaced recordings (metrics.rhythm.beat_cv)';
    % ---- QC ----------------------------------------------------------------
    'n_beats',           'Beats analysed (alternans)',           'scalar: number of beats segmented from analog1 for the alternans analysis';
    'tissue_frac_v',     'Tissue fraction (V mask)',             'scalar: fraction of the frame inside the adaptive SNR mask, voltage camera';
    'tissue_frac_ca',    'Tissue fraction (Ca mask)',            'scalar: fraction of the frame inside the adaptive SNR mask, calcium camera';
    'apd_valid_frac_v',  'APD valid pixel fraction (V)',         'scalar: pixels with a finite APD80 / pixels with a finite LAT';
    'catd_valid_frac_ca','CaTD valid pixel fraction (Ca)',       'scalar: pixels with a finite CaTD80 / pixels inside the Ca mask';
    'v_polarity_conf',   'V polarity confidence (stimulus)',    'scalar: post-stimulus deflection of the voltage camera (check_polarity_paced), +1 upright to -1 inverted. NEGATIVE means the stored conditioned data is upside-down and every voltage metric for that recording is invalid; re-condition it';
    'ca_polarity_conf',  'Ca polarity confidence (stimulus)',   'scalar: same test on the calcium camera. Conditioning decides polarity per recording from signal shape, which fails at fast pacing because the transient fills the cycle; a negative value here marks a recording it flipped in error';
    'pacing_hz',         'Pacing rate measured [Hz]',            'scalar: 1000 / median inter-stimulus interval of analog1 (ms)';
    'capture_ratio',     'Capture ratio (DF / pacing rate)',     'scalar: voltage dominant frequency / measured pacing rate; ~1 = 1:1 capture, ~0.5 = 2:1 block. Functional refractory period = shortest CL still at ~1';
    'v_ca_identical',    'V and Ca maps identical (QC flag)',    'scalar: 1 if the APD80 map equals the CaTD80 map or the V and Ca activation maps are equal (would mean both cameras were read from the same data), else 0';
    };
    arr = {'wf_per_frame_v', 'wf_rate_v', 'wf_life_ms_v', 'wf_frac_rate_v', 'wf_collision_rate_v', ...
           'wf_expiry_rate_v', 'wf_breakthrough_rate_v', 'wf_reentry_rate_v', 'ps_per_frame_v', ...
           'ps_rate_v', 'ps_life_ms_v', 'rotor_n_v', 'rotor_life_max_ms_v', 'rotor_frac_time_v', 'beat_cv_v'}';
end
