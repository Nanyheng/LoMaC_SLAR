function run_dir = make_run_dir(test_, run_tag)
%MAKE_RUN_DIR Return the directory for this run

run_dir = fullfile(test_.out_dir, char(test_.name), char(run_tag));
end
