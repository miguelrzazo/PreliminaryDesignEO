%% Inputs from the selected design; edit config below for an auxiliary study.
studies = missionStudyInputs();
config = studies.phasing;
results = runPhasingStudy(config);
fprintf('Periodo final: %.2f min; periodo de fase: %.2f min\n',results.finalPeriod_s/60,results.phasePeriod_s/60);
fprintf('Desfase de 180 grados: %.1f dias, %.1f orbitas\n',results.phasingDuration_s/86400,results.phaseOrbitCount);
