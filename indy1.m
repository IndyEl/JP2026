addpath('/Users/lyla/Downloads/JP1/')
addpath('/Users/lyla/Downloads/JP1/slepian_alpha-master/')
addpath('/Users/lyla/Downloads/JP1/slepian_charlie-master/')
addpath('/Users/lyla/Downloads/JP1/MEALPix-master/src/')

clear

%%
% Get data
    % Earth Data
    load topo

    % CMB Data
    wmap='wmap_band_imap_r9_9yr_V_v5.fits';
    cmbar=fitsread(wmap, 'binarytable', 1);
    cmbt=double(cmbar{1});
    cmbte=cmbt(:);
    nside = sqrt(numel(cmbte) / 12);
    ipix=1:numel(cmbte);
    cmbang=pix2ang(512, ipix, 'nest', true);
    cmbtheta=cellfun(@(x) x(1), cmbang);
    cmbphi=cellfun(@(x) x(2), cmbang);
    cmbtheta=cmbtheta(:);
    cmbphi=cmbphi(:);
    cmblat=90 - rad2deg(cmbtheta);          
    cmblon=rad2deg(cmbphi); 
    cmblatv=linspace(-89.5, 89.5, 180);   
    cmblonv=linspace(0.5, 359.5, 360);    
    [cmbLON_GRID, cmbLAT_GRID]=meshgrid(cmblonv, cmblatv);
    cmblon_pad=[cmblon; cmblon - 360; cmblon + 360];
    cmblat_pad=[cmblat; cmblat; cmblat];
    cmbval_pad=[cmbte; cmbte; cmbte];
    F=scatteredInterpolant(cmblon_pad, cmblat_pad, cmbval_pad, 'linear', 'nearest');
    cmb=F(cmbLON_GRID, cmbLAT_GRID);
    

% Do Calculations
    % Whole Earth Calculations
    lmcosi=xyz2plm(topo,120);
    [Sl,l]=plm2spec(lmcosi);
    % Partial Earth Calculations
    topo2=topo;
    oshan=topo<0;
    oshanf=sum(oshan(:))/numel(oshan);
    topo2(oshan)=0;
    lmcosi2=xyz2plm(topo2,120);
    [Sl2,l2]=plm2spec(lmcosi2);

    % Whole CMB Calculations
    lmcosi3=xyz2plm(cmb,120);
    [Sl3,l3]=plm2spec(lmcosi3);
    Slc3=Sl3.*l3/2*pi;
    % Partial CMB Calculations
    cmb2=cmb;
    belt=cmb>0.1;
    beltf=sum(belt(:))/numel(belt);
    cmb2(belt)=0;
    lmcosi4=xyz2plm(cmb2,120);
    [Sl4,l4]=plm2spec(lmcosi4);
    Slc4=Sl4.*l4/2*pi;


%% 
% Graphics
    % Whole Earth
    figure(1)
    clf
    subplot(221)
    imagesc(topo)
    cb=colorbar;
    cb.Ticks=[-7000,-3500,0,2500,5000];
    cb.TickLabels={'-7','3.5','0','2.5','5'};
    cb.Label.String='Elevation (km)';
    xticks([50 150 250 350])
    xticklabels({5725, 171450, 28571, 40000})
    xlabel('Distance (km)')
    yticks([45 90 135 180])
    yticklabels({3000, 6000, 9000, 12000})
    ylabel('Distance (km)')
    title('Whole Earth Topography');
    axis xy image
    subplot(222)
    loglog(l,Sl)
    ylabel("Power")
    xlabel("Degree ($\ell$)", 'Interpreter', 'latex')
    title('Whole Earth Spectral Density');
    % Partial Earth, adjusted for area
    subplot(223)
    imagesc(topo2)
    cb=colorbar;
    cb.Ticks=[-500,300,1000,1500,2000];
    cb.TickLabels={'-7','3.5','0','2.5','5'};
    cb.Label.String='Elevation (km)';
    clim([-500,2000])
    xticks([50 150 250 350])
    xticklabels({5725, 171450, 28571, 40000})
    xlabel('Distance (km)')
    yticks([45 90 135 180])
    yticklabels({3000, 6000, 9000, 12000})
    ylabel('Distance (km)')
    title('Partial Earth Topography');
    axis xy image
    subplot(224)
    loglog(l,Sl)
    hold on
    loglog(l2,Sl2/(1-oshanf)^2)
    hold off
    ylabel("Power")
    xlabel("Degree ($\ell$)", 'Interpreter', 'latex')
    title('Partial Earth Spectral Density');

    % Save the figure using
    print('-dpdf','indy1_1')

    % Whole CMB
    figure(2)
    clf
    subplot(221)
    axesm('mollweid','frame','on','grid','on')
    tightmap;
    pcolorm(cmbLAT_GRID, cmbLON_GRID, cmb);
    set(gca, 'YDir', 'normal'); 
    clim([-0.2, 0.2]);
    colormap("jet");
    cb=colorbar("southoutside");
    cb.Ticks=[-0.2,-0.1,0,0.1,0.2];
    cb.TickLabels={'-200','-100','0','100','200'};
    xlabel('Temperature (\muK)')
    title('Whole CMB Temperature');
    subplot(222)
    loglog(l3,Slc3)
    ylabel("Power")
    xlabel("Multipole Moment ($\ell$)", 'Interpreter', 'latex')
    title('Whole CMB Spectral Density')
    % Partial CMB, adjusted for area
    subplot(223)
    axesm('mollweid','frame','on','grid','on')
    tightmap;
    pcolorm(cmbLAT_GRID, cmbLON_GRID, cmb2);
    clim([-0.1,0.1])
    cb=colorbar("southoutside");
    cb.Ticks=[-0.1,-0.05,0,0.05,0.1];
    cb.TickLabels={'-200','-100','0','100','200'};
    xlabel('Temperature (\muK)')
    title('Partial CMB Temperature');
    axis xy image
    subplot(224)
    loglog(l3,Slc3)
    hold on
    loglog(l4,Slc4/(1-beltf)^2)
    hold off
    ylabel("Power")
    xlabel("Multipole Moment ($\ell$)", 'Interpreter', 'latex')
    title('Partial CMB Spectral Density');

    % Save the figure using
    print('-dpdf','indy1_2')
