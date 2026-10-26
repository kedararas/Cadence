function cadence_parse_recording_name_test
%CADENCE_PARSE_RECORDING_NAME_TEST  Regression test for the Condition and
%concentration read from recording file names.
%
%   cadence_parse_recording_name_test
%
%   Errors on the first failure; prints PASS otherwise.  Run it after any edit
%   to cadence_parse_recording_name.
%
%   Why it exists: the parser read only a bare IP tag, so concentration-tagged
%   drug files (0.5uMIP, 3uMIP) got a blank Condition and were summarized as
%   baseline (P3: 35 CT46 recordings, experiments P015-P019, found 2026-10-26).
%   The fresh-drug check names its files ISO100nM, ISO1uM, VEH and OLDISO.

    % {file name, condition, concentration (nM, NaN = none), CL (ms)}
    cases = {
        % P3 slices, bare IP (already read correctly)
        '33-M11Ch4N-Pig-D2-20260617-CT34-IP-1500ms-3V-conditioned.mat',     "IP",     NaN,  1500
        % P3 slices, concentration-tagged IP that read as blank
        '36-M5Ch5M-Pig-D3-20260622-CT46-B-0.5uMIP_2000ms-3V-conditioned.mat', "IP",    500,  2000
        '37-M5Ch5M-Pig-D3-20260622-CT46-B-0.5uMIP_ 1500ms-3V-conditioned.mat', "IP",   500,  1500
        '168-M11Ch7M-Pig-D4-20260624-CT46-0.5uMIP-500ms-3V-conditioned.mat',  "IP",    500,   500
        '171-M11Ch7M-Pig-D4-20260624-CT46-0.5uMIP-250ms-3V-conditioned.mat',  "IP",    500,   250
        % P5 wedges
        '7-Pig-Wedge-P1-20260609-4PM-3uMIP-500ms-4v-conditioned.mat',         "IP",   3000,   500
        % other spellings: prefix or suffix concentration, any case
        '5-Pig-Wedge-P1-20260609-4PM-100nMIP-500ms-4v.mat',                   "IP",    100,   500
        '5-Pig-Wedge-P1-20260609-4PM-100nmip-500ms-4v.mat',                   "IP",    100,   500
        '12-M1Ch1N-Pig-D5-20261103-ISO100nM-500ms-3V-conditioned.mat',        "IP",    100,   500
        '13-M1Ch1N-Pig-D5-20261103-ISO1uM-500ms-3V-conditioned.mat',          "IP",   1000,   500
        '14-M1Ch1N-Pig-D5-20261103-iso1um-500ms-3V.mat',                      "IP",   1000,   500
        % fresh-drug check controls: their own conditions, not baseline
        '15-M1Ch1N-Pig-D5-20261103-VEH-500ms-3V-conditioned.mat',             "VEH",     NaN,  500
        '16-M1Ch1N-Pig-D5-20261103-OLDISO-500ms-3V-conditioned.mat',          "OLDISO",  NaN,  500
        '17-M1Ch1N-Pig-D5-20261103-B-VEH-500ms-3V.mat',                       "VEH",     NaN,  500
        % baseline and untagged names are unchanged
        '05-Rat-R2-20250511-8AM-Baseline-200ms-3v-metrics.mat',               "Baseline", NaN, 200
        '12-M1Ch1N-Pig-D7-20260714-Day0-B-500ms-3V-conditioned.mat',          "",        NaN,  500
        % IP must not match inside other tokens
        '20-Pig-Strip-20260609-4PM-500ms-4v.mat',                             "",        NaN,  500
        '21-Pig-Wedge-P1-20260609-4PM-IPX-500ms-4v.mat',                      "",        NaN,  500
        '22-Pig-Wedge-P1-20260609-4PM-500ms-4v-Tip.mat',                      "",        NaN,  500
        '23-M1Ch1N-Pig-D5-20261103-ISOLATED-500ms-3V.mat',                    "",        NaN,  500
        % older underscore form
        '3_12_8_2025_Rat_WH_CT14_8PM_R18_IP_150ms_4v.mat',                    "IP",      NaN,  150
    };

    for k = 1:size(cases, 1)
        f = fullfile('/data', 'P3', cases{k,1});
        m = cadence_parse_recording_name(f);
        assert(m.condition == cases{k,2}, 'test:condition', '%s: condition "%s", expected "%s"', ...
               cases{k,1}, m.condition, cases{k,2});
        assert(isequaln(m.concentration_nM, cases{k,3}), 'test:concentration', ...
               '%s: concentration %g nM, expected %g', cases{k,1}, m.concentration_nM, cases{k,3});
        assert(isequaln(m.CL_ms, cases{k,4}), 'test:CL', '%s: CL %g, expected %g', ...
               cases{k,1}, m.CL_ms, cases{k,4});
    end

    % ordering used by the summary: baseline first, then vehicle, drug, old stock
    r = cadence_condition_rank(["OLDISO"; "IP"; "VEH"; ""; "Baseline"; "other"]);
    assert(isequal(r(:)', [3 2 1 0 0 4]), 'test:rank', 'condition rank %s', mat2str(r(:)'));

    fprintf('cadence_parse_recording_name_test: PASS (%d names)\n', size(cases, 1));
end
