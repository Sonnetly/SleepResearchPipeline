function tests = test_fp_score_alignment
% Checks for first-row preservation, clock offsets and exact transitions.
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'functions'));
    testCase.TestData.edf = struct('StartDate', '01.12.26', 'StartTime', '13.00.00');
end

function testTextScoresRetainFirstEpochAndSelectedRows(testCase)
    file = [tempname '.tsv'];
    cleanup = onCleanup(@() delete(file)); %#ok<NASGU>
    lines = ["Channels:" + sprintf('\t') + "1"; "Count:"; "Start:"; "End:"; ...
        "Parameters"; "NREM"; "REM"; "Unscored"; "Wake"; ""; ...
        "Date|Time|Time Stamp|Time from Start|User_0_Numeric"; ...
        "12/01/2026|12:59:59|46357.166658414|0|1.000000e+00"; ...
        "12/01/2026|13:00:04|46357.166716285|5|1.000000e+00"; ...
        "12/01/2026|13:00:09|46357.166774155|10|1.290000e+02"];
    writelines(replace(lines, '|', sprintf('\t')), file);
    [scores, meta] = fp_load_sleep_scores(file, 'E11');
    verifyEqual(testCase, scores, [1;1;129]);
    verifyEqual(testCase, fp_load_sleep_scores(file, 'E12'), scores);
    aligned = fp_align_sleep_scores(meta, testCase.TestData.edf, 5, numel(scores));
    verifyEqual(testCase, aligned.time_sec, [-0.7130304;4.2869696;9.2869696], 'AbsTol', 1e-4);
    verifyEqual(testCase, meta.timestamp_clock_offset_min, 540);
    [cropped, meta] = fp_load_sleep_scores(file, 'E13:E14');
    aligned = fp_align_sleep_scores(meta, testCase.TestData.edf, 5, numel(cropped));
    verifyEqual(testCase, cropped, [1;129]);
    verifyEqual(testCase, aligned.time_sec, [4.287024;9.287024], 'AbsTol', 1e-4);
end

function testOffsetsAndMidnight(testCase)
    edf = testCase.TestData.edf;
    for offset = [-9 -5 -1 4.5 9]
        meta = struct('start_datetime', datetime(2026,12,1,13,0,0) + seconds(offset), 'elapsed_sec', [0;5;10]);
        aligned = fp_align_sleep_scores(meta, edf, 5, 3);
        verifyEqual(testCase, aligned.time_sec, offset + [0;5;10]);
    end
    edf.StartDate = '02.12.26'; edf.StartTime = '00.00.00';
    meta.start_datetime = datetime(2026,12,1,23,59,55);
    aligned = fp_align_sleep_scores(meta, edf, 5, 3);
    verifyEqual(testCase, aligned.time_sec, [-5;0;5]);
end

function testMissingClockRequiresExplicitOverride(testCase)
    meta = struct('start_datetime', NaT, 'elapsed_sec', []);
    verifyError(testCase, @() fp_align_sleep_scores(meta,testCase.TestData.edf,5,3), 'fp:MissingScoreClock');
    aligned = fp_align_sleep_scores(meta,testCase.TestData.edf,5,3,duration(12,59,55));
    verifyEqual(testCase, aligned.time_sec, [-5;0;5]);
    meta.start_datetime = datetime(2026,12,1,13,0,0);
    meta.elapsed_sec = [0;5;15];
    verifyError(testCase, @() fp_align_sleep_scores(meta,testCase.TestData.edf,5,3), 'fp:ScoreEpochMismatch');
end

function testPartialEpochAndUnscoredEdges(testCase)
    t = (-3:12)';
    for enabled = [false true]
        r = fp_analyze_transitions([1;2],5,t,t,1,'test',struct('enabled',false), ...
            struct('enabled',enabled,'min_bout_sec',5),[-1;4]);
        expected = zeros(size(t)); expected(t>=-1 & t<4)=1; expected(t>=4 & t<9)=2;
        verifyEqual(testCase,r.stages_1hz,expected);
        verifyEqual(testCase,r.sample_included,t>=-1 & t<9);
        verifyEqual(testCase,r.transition_times_sec,4);
        verifyEqual(testCase,r.per_pair(1).mean_trace,[3 4 5]);
    end
end

function testFractionalBoundariesPercentAndZ(testCase)
    scores = [ones(6,1);2*ones(6,1)];
    starts = -4.5 + (0:11)'*5;
    for fs = [1 10]
        t = 0.083083 + (0:1/fs:54)';
        r = fp_analyze_transitions(scores,5,t,t,2,'%',struct('enabled',false), ...
            struct('enabled',true,'min_bout_sec',30),starts);
        z = fp_analyze_transitions(scores,5,t,2*t+1,2,'z',struct('enabled',false), ...
            struct('enabled',true,'min_bout_sec',30),starts);
        verifyEqual(testCase,r.transition_times_sec,25.5);
        verifyEqual(testCase,r.per_pair(1).mean_trace,25.5+r.time_axis_sec,'AbsTol',1e-10);
        verifyEqual(testCase,z.per_pair(1).mean_trace,2*r.per_pair(1).mean_trace+1,'AbsTol',1e-10);
        verifyEqual(testCase,r.stages_1hz,z.stages_1hz);
    end
end

function testNoTransitionWindowAcrossArtifactGap(testCase)
    t = [0:24 36:59]';
    r = fp_analyze_transitions([ones(6,1);2*ones(6,1)],5,t,t,3,'test', ...
        struct('enabled',false),struct('enabled',false),(0:11)'*5);
    verifyEqual(testCase,r.per_pair(1).n,0);
end

function testSingleEpochCoverage(testCase)
    t = (0:15)';
    r = fp_analyze_transitions(2,5,t,t,1,'test',struct('enabled',false), ...
        struct('enabled',false),4.5);
    verifyEqual(testCase,r.stages_1hz,2*double(t>=4.5 & t<9.5));
    verifyEqual(testCase,r.n_per_state,[0 5 0]);
end
