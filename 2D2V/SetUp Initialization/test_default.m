function test_ = test_default(test_)
%TEST_DEFAULT Default experiment/driver settings.

% Specify the name and special parameter of the current test type                
if test_.type_num == 1
    test_.name = "single";
end

% Output control
test_.out_dir   = "Output_files";     % root directory for all outputs
test_.save_data = true;         % save results to disk
test_.plot_fig  = true;         % generate plots
test_.verbose   = true;         % print runtime information


end