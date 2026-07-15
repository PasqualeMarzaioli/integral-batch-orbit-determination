% saveNamedFigure.m — Conditionally export a figure to PNG.
% When saveFlag is true, writes figureHandle into folder as fileName.png
% at 300 dpi after hiding interactive axes controls.
% Author: Pasquale Marzaioli

function saveNamedFigure(figureHandle, fileName, saveFlag, folder)
% Export only on request while keeping descriptive and stable names in the script.
if ~saveFlag
    return;
end
if ~isfolder(folder)
    mkdir(folder);
end
% Hide interactive controls so exported research figures contain only data.
axesHandles = findall(figureHandle, "Type", "axes");
for axisIndex = 1:numel(axesHandles)
    axesHandles(axisIndex).Toolbar.Visible = "off";
end
exportgraphics(figureHandle, fullfile(folder, string(fileName) + ".png"), ...
    "Resolution", 300);
end
