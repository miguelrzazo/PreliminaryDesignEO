function publishDesignPointFigures(src)
%PUBLISHDESIGNPOINTFIGURES Render only the selected-design maps from saved grids.
% No numerical analysis or unrelated thesis figures are regenerated.
root = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1, src = fullfile(root,'Compiled data'); end
missionFigures = fullfile(root,'Latex_Code','5.Mission');
r = jsondecode(fileread(fullfile(src,'Mission','summary.json')));
plotDefaultsCleanup = configureThesisPlotDefaults();
for item = {'MTF','SNR'}
    name = item{1};
    if strcmp(name,'MTF'), band=2; detector=r.selected.ID_Detector; threshold=0.25; else, band=3; detector=r.selected.ID_Detector+3; threshold=400; end
    file=sprintf('%s_Lambda%d_Detector%d_Telescopio%d_resultados.csv',name,band,detector,r.telescope_index);
    t=readtable(fullfile(src,'Pipeline',name,file),'ReadRowNames',true);
    h=str2double(erase(t.Properties.RowNames,'Alt_'));
    d=str2double(erase(t.Properties.VariableNames,'Diam_'));
    figure('Visible','off','Position',[100 100 900 700],'Theme','light');
    imageHandle=imagesc(d,h,t{:,:}); set(imageHandle,'AlphaData',~isnan(t{:,:}));
    set(gca,'Color','w','YDir','normal'); colormap(parula(256));
    if strcmp(name,'MTF'), wavelength=2.01; else, wavelength=0.76; end
    values=t{:,:};
    clim([threshold max(values(:),[],'omitnan')]);
    [~,hi]=min(abs(h-r.selected.Altura_km));
    [~,di]=min(abs(d-r.selected.Diametro_Pupila_mm));
    if strcmp(name,'MTF'), expected=r.selected.MTF_a_Nyquist_lambda2; else, expected=r.selected.SNR_lambda3; end
    assert(abs(values(hi,di)-expected)<1e-9*max(1,abs(expected)), ...
        'eo:DesignPointMismatch','Saved %s grid does not match the selected design.',name);
    cb=colorbar; cb.Label.String=name; cb.Label.Interpreter='latex'; cb.TickLabelInterpreter='latex';
    title(sprintf('%s - Refractivo - Detector %d\n($\\lambda$ = %.2f $\\mu$m, Blanco: %s $< %g$)',name,r.selected.ID_Detector,wavelength,name,threshold),'Interpreter','latex','FontSize',14);
    xlabel('Di\''ametro de Pupila (mm)','Interpreter','latex'); ylabel('Altura Orbital (km)','Interpreter','latex');
    markDesign(r.selected.Diametro_Pupila_mm,r.selected.Altura_km);
    saveFigure(fullfile(missionFigures,['design_point_' lower(name) '.pdf']));
end

% Retain the original coverage heatmap, with the current design point.
file=sprintf('%d Satelite(s); %d Telescopio(s): %s; Detector %d',r.selected.Num_Satelites,r.selected.Num_Telescopios,r.selected.Tipo_Telescopio,r.selected.ID_Detector);
coverage=readmatrix(fullfile(src,'Pipeline','coverage',['coverage_' file '.csv']));
h=(200:10:1000).'; swath=20:10:500;
assert(isequal(size(coverage),[numel(h),numel(swath)]),'eo:CoverageAxes','Unexpected coverage axes.');
figure('Visible','off','Position',[100 100 1000 600],'Theme','light');
hm=imagesc(swath,h,coverage); set(hm,'AlphaData',isfinite(coverage));
set(gca,'Color','w','YDir','normal'); colormap(parula(256)); clim([1 r.revisit_requirement_days]);
cb=colorbar; cb.Label.String='Tiempo de revisita (dias)'; cb.Label.Interpreter='latex'; cb.TickLabelInterpreter='latex'; hold on;
plot(2*h*tand(10),h,'r--','LineWidth',1.5,'DisplayName','Limite FoV');
for detectorCount=1:3
    xline(detectorCount*2048*r.selected.GSD/1000,'k--',sprintf('%d Det',detectorCount),'HandleVisibility','off');
end
xlabel('Swath (km)','Interpreter','latex'); ylabel('Altura (km)','Interpreter','latex');
title(sprintf('Tiempo Revisita - %s\n(Blanco: sin resultado admisible; requisito $%g$ dias)',file,r.revisit_requirement_days),'Interpreter','latex');
xlim([min(swath) max(swath)]); ylim([min(h) max(h)]); legend('Location','southeast','Interpreter','latex');
markDesign(r.selected.Swath_Requerido_km,r.selected.Altura_km);
saveFigure(fullfile(missionFigures,'design_point_coverage.pdf'));

end

function markDesign(x,y)
hold on; plot(x,y,'ro','MarkerFaceColor','r','MarkerSize',6,'HandleVisibility','off');
text(x+8,y+60,'Punto de dise\~no','Interpreter','latex','FontSize',16, ...
    'BackgroundColor','white','EdgeColor','black');
plot([x+8,x],[y+50,y],'k-','LineWidth',1.5,'HandleVisibility','off');
end
function saveFigure(file)
% Flatten the complete figure, including axes and colorbar. Mixed vector
% and transparent image exports can be displaced by some PDF viewers.
set(gcf,'Color','w');
exportgraphics(gcf,file,'ContentType','image','Resolution',400, ...
    'BackgroundColor','white');
close(gcf);
fprintf('Updated %s\n',file);
end
