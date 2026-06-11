function run_dir = prepare_output_dir(test_, cfg, grid)
    tag = make_run_tag(cfg, grid, test_);
    run_dir = make_run_dir(test_, tag);

    if test_.save_data || test_.plot_fig
        if ~isfolder(run_dir)
            mkdir(run_dir);
        end
    end
end