function tests = test_fp_bout_filter
% Scientific-behavior checks for optional bout-based state/transition analysis.
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root, 'functions'));
    testCase.TestData.noPlot = struct('enabled', false);
    testCase.TestData.on = struct('enabled', true, 'min_bout_sec', 30);
end

function testInclusiveThresholdAndEpochConversion(testCase)
    scores = [ones(5,1); 2*ones(6,1); 3*ones(7,1)];
    b = fp_classify_bouts(scores, 5, true, 30);
    verifyEqual(testCase, b.min_epochs, 6);
    verifyEqual(testCase, b.included, [false;true;true]);
    b = fp_classify_bouts(scores, 5, true, 31);
    verifyEqual(testCase, b.min_epochs, 7);
    verifyEqual(testCase, b.effective_min_bout_sec, 35);
    verifyEqual(testCase, b.included, [false;false;true]);
    b = fp_classify_bouts(ones(8,1), 4, true, 30);
    verifyEqual(testCase, b.min_epochs, 8);
    verifyTrue(testCase, b.included);
    b = fp_classify_bouts(ones(5,1), 6, true, 30);
    verifyEqual(testCase, b.min_epochs, 5);
    verifyTrue(testCase, b.included);
end

function testEqualWeightBoutMeansAndSem(testCase)
    scores = [ones(6,1);2*ones(6,1);ones(12,1);2;3*ones(6,1)];
    t = (0:numel(scores)*5-1)';
    bout = fp_classify_bouts(scores,5,true,30);
    sample_id = repelem(bout.epoch_bout_id,5);
    levels = [2;3;8;1000;4];
    y = levels(sample_id);
    r = fp_analyze_transitions(scores,5,t,y,2,'test',testCase.TestData.noPlot,testCase.TestData.on);
    verifyEqual(testCase, r.mean_per_state, [5 3 4], 'AbsTol',1e-12);
    verifyEqual(testCase, r.n_per_state, [2 1 1]);
    verifyEqual(testCase, r.sem_per_state(1), 3, 'AbsTol',1e-12);
    verifyTrue(testCase, all(isnan(r.sem_per_state(2:3))));
    verifyEqual(testCase, r.state_summary_unit, 'bouts');
    verifyEqual(testCase, r.stages_1hz, repelem(scores,5));
    verifyEqual(testCase, r.time_1hz,t);
    verifyFalse(testCase, any(r.sample_included(sample_id==4)));
    verifyEqual(testCase, [r.per_pair.n], [1 1 0 0]);
end

function testDisabledRetainsSampleWeighting(testCase)
    scores = [ones(6,1);2*ones(6,1);ones(12,1);2;3*ones(6,1)];
    t = (0:numel(scores)*5-1)';
    bout = fp_classify_bouts(scores,5,false,30);
    levels = [2;3;8;1000;4];
    y = levels(repelem(bout.epoch_bout_id,5));
    r = fp_analyze_transitions(scores,5,t,y,2,'test',testCase.TestData.noPlot,struct('enabled',false,'min_bout_sec',30));
    stages = repelem(scores,5);
    for state=1:3
        v=y(stages==state);
        verifyEqual(testCase,r.mean_per_state(state),mean(v),'AbsTol',1e-12);
        verifyEqual(testCase,r.sem_per_state(state),std(v)/sqrt(numel(v)),'AbsTol',1e-12);
    end
    verifyEqual(testCase,r.mean_per_state(1),6,'AbsTol',1e-12);
    verifyEqual(testCase,r.state_summary_unit,'samples');
    verifyEqual(testCase,[r.per_pair.n],[2 1 1 0]);
    defaultResult=fp_analyze_transitions(scores,5,t,y,2,'test',testCase.TestData.noPlot);
    verifyEqual(testCase,defaultResult.mean_per_state,r.mean_per_state);
end

function testNoArtificialTransitionsAcrossShortBout(testCase)
    scores=[2*ones(6,1);1;3*ones(6,1);ones(6,1)];
    t=(0:numel(scores)*5-1)';
    r=fp_analyze_transitions(scores,5,t,sin(t),2,'test',testCase.TestData.noPlot,testCase.TestData.on);
    verifyEqual(testCase,r.per_pair(3).n,0); % NREM -> brief Wake -> REM is NOT NREM -> REM.
    verifyEqual(testCase,r.per_pair(4).n,1);
    verifyEqual(testCase,r.stages_1hz,repelem(scores,5));
end

function testWholeBoutQualifiesAcrossHourBoundary(testCase)
    scores=2*ones(2160,1);
    scores(717:724)=1; % 40 s Wake at 3580-3620 s; only 20 s in each segment.
    t=(0:10799)';
    y=zeros(size(t));
    y(t>=3580 & t<3600)=2;
    y(t>=3600 & t<3620)=8;
    r=fp_analyze_transitions(scores,5,t,y,2,'test',testCase.TestData.noPlot,testCase.TestData.on);
    verifyEqual(testCase,r.n_per_state(1),1);
    verifyEqual(testCase,r.mean_per_state(1),5);
    verifyEqual(testCase,r.segmented(1).n_per_state(1),1);
    verifyEqual(testCase,r.segmented(2).n_per_state(1),1);
    verifyEqual(testCase,r.segmented(1).mean_per_state(1),2);
    verifyEqual(testCase,r.segmented(2).mean_per_state(1),8);
end

function testPercentZAndPhotometryRatesUseSameBouts(testCase)
    scores=[ones(6,1);2*ones(8,1);ones(2,1);2*ones(6,1);3*ones(6,1);ones(8,1)];
    for fs=[1 10]
        t=0.083083+(0:1/fs:numel(scores)*5-1/fs)';
        y=sin(t/17);
        p=fp_analyze_transitions(scores,5,t,y*100,2,'%',testCase.TestData.noPlot,testCase.TestData.on);
        z=fp_analyze_transitions(scores,5,t,(y-mean(y))/std(y),2,'z',testCase.TestData.noPlot,testCase.TestData.on);
        verifyEqual(testCase,p.sample_included,z.sample_included);
        verifyEqual(testCase,p.n_per_state,z.n_per_state);
        verifyEqual(testCase,[p.per_pair.n],[1 0 1 1]);
        verifyEqual(testCase,[p.per_pair.n],[z.per_pair.n]);
        verifyEqual(testCase,p.bout_filter.min_epochs,6);
    end
end

function testExcludedAndMissingBoutsDoNotCountInSem(testCase)
    scores=[ones(6,1);2*ones(6,1);ones(6,1)];
    t=(0:numel(scores)*5-1)';
    y=2*ones(size(t)); y(t<30)=NaN;
    r=fp_analyze_transitions(scores,5,t,y,2,'test',testCase.TestData.noPlot,testCase.TestData.on);
    verifyEqual(testCase,r.n_per_state,[1 1 0]);
    verifyEqual(testCase,r.mean_per_state(1),2);
    verifyTrue(testCase,isnan(r.sem_per_state(1)));
    r=fp_analyze_transitions([1;2;3],5,(0:14)',zeros(15,1),1,'test',testCase.TestData.noPlot,testCase.TestData.on);
    verifyEqual(testCase,r.n_per_state,[0 0 0]);
    verifyTrue(testCase,all(isnan(r.mean_per_state)));
    verifyEqual(testCase,[r.per_pair.n],[0 0 0 0]);
end

function testSingleScoredEpochAndRowScores(testCase)
    r=fp_analyze_transitions(2,5,(0:4)',ones(5,1),1,'test',testCase.TestData.noPlot,struct('enabled',true,'min_bout_sec',5));
    verifyEqual(testCase,r.n_per_state,[0 1 0]);
    verifyEqual(testCase,r.mean_per_state(2),1);
    r=fp_analyze_transitions([ones(1,6),2*ones(1,6)],5,(0:59)',ones(60,1),1,'test',testCase.TestData.noPlot,testCase.TestData.on);
    verifyEqual(testCase,[r.per_pair.n],[1 0 0 0]);
end

function testInvalidToggleRejected(testCase)
    verifyError(testCase,@() fp_classify_bouts([1;2],5,2,30),'fp:InvalidBoutFilter');
end

