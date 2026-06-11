function createGifFromFigs(figPrefix, numFigs, gifFilename, delayTime)
    % figPrefix: Prefix of .fig files (e.g., 'fig' for fig1.fig, fig2.fig, ...)
    % numFigs: Number of .fig files
    % gifFilename: Name of the output GIF file (e.g., 'output.gif')
    % delayTime: Delay time between frames in the GIF (in seconds)

    for idx = 1:numFigs
        % Construct the .fig file name
        figName = sprintf('%s%d.fig', figPrefix, idx);
        
        % Load the figure
        openfig(figName, 'invisible');
        
        % Capture the plot as an image
        frame = getframe(gcf);
        im = frame2im(frame);
        [imind,cm] = rgb2ind(im,256);
        
        % Write to the GIF File
        if idx == 1
            imwrite(imind, cm, gifFilename, 'gif', 'Loopcount', inf, 'DelayTime', delayTime);
        else
            imwrite(imind, cm, gifFilename, 'gif', 'WriteMode', 'append', 'DelayTime', delayTime);
        end
        
        % Close the figure
        close(gcf);
    end
end
