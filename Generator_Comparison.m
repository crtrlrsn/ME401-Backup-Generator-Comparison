%% ME 401 | Backup Generator Cycle Comparison
% Track D: Otto, Diesel and Brayton cycles for a 30 kW, 24 h outage.
% Run Generator_Comparison from the MATLAB Command Window.
% MATLAB R2020a or newer; no extra toolboxes. Keep the original data/ folder.
% All case inputs and equipment data are read from Excel files in data/.
% Gasoline results are estimates; diesel and C30 results use published data.
clear; clc; close all;
root = fileparts(mfilename('fullpath'));
if isempty(root) || ~isfolder(fullfile(root,'data')), root = pwd; end
D = fullfile(root,'data'); O = fullfile(root,'Results');
assert(isfolder(D),'Set MATLAB Current Folder to the extracted project folder.');
if ~isfolder(O), mkdir(O); end

%% 1. Import Excel data and assumptions
A = readInputs(fullfile(D,'Model_Assumptions.xlsx'),'Settings');
S = readtable(fullfile(D,'Model_Assumptions.xlsx'),'Sheet','CycleSweeps');
G = readInputs(fullfile(D,'Otto_Gasoline.xlsx'),'Specs');
K = readInputs(fullfile(D,'Diesel_Generator.xlsx'),'Specs');
B = readInputs(fullfile(D,'Brayton_Microturbine.xlsx'),'Specs');
F = readInputs(fullfile(D,'Fuel_Properties_and_Prices.xlsx'),'Properties');
P = readtable(fullfile(D,'Fuel_Properties_and_Prices.xlsx'),'Sheet','Prices');
C = readtable(fullfile(D,'Diesel_Generator.xlsx'),'Sheet','FuelCurve');
sourceTable = readtable(fullfile(D,'Model_Assumptions.xlsx'),'Sheet','Sources');
pg = priceOf(P,'Gasoline'); pd = priceOf(P,'Diesel'); pn = priceOf(P,'NaturalGas');
% Exact unit conversion constants, not equipment assumptions.
MJ_Btu = 0.00105505585262; L_gal = 3.785411784; MJ_kWh = 3.6;
LHVg = mean([F.gasoline_LHV_low_Btu_gal,F.gasoline_LHV_high_Btu_gal])*MJ_Btu;
LHVd = F.diesel_LHV_Btu_gal*MJ_Btu;
HHVn = F.natural_gas_HHV_Btu_scf*MJ_Btu;
loadkW = A.required_power_kW; hours = A.outage_hours; E = loadkW*hours;
assert(loadkW>0 && hours>0 && A.gamma_air>1 && A.R_air_kJ_kgK>0);
assert(all([pg,pd,pn,LHVg,LHVd,HHVn]>0));
assert(G.efficiency_low_assumed>0 && G.efficiency_low_assumed<=G.full_load_efficiency_assumed && G.full_load_efficiency_assumed<=G.efficiency_high_assumed && G.efficiency_high_assumed<1);
assert(A.price_sensitivity_fraction>=0 && A.price_sensitivity_fraction<1 && A.site_derate_max_fraction>=0 && A.site_derate_max_fraction<1);
fprintf('Required power: %.1f kW | Duration: %.1f h | Energy: %.1f kWh\n',loadkW,hours,E);
disp(sourceTable);

%% 2. Ideal four-state thermodynamic models
% Air-standard, constant specific heats, internally reversible compression/expansion.
% Ideal cycle efficiencies are NOT used to estimate actual generator fuel consumption.
names = ["Otto";"Diesel";"Brayton"];
params = [A.otto_r_base,A.otto_qin_kJ_kg; A.diesel_r_base,A.diesel_cutoff_base; A.brayton_rp_base,A.brayton_T3_K];
base = cell(3,1); eta = zeros(3,1); qin=eta; qout=eta; work=eta;
Tstate = zeros(12,1); Pstate=Tstate; Vstate=Tstate; sstate=Tstate;
for k=1:3
    z = cycle(names(k),params(k,1),params(k,2),A);
    assert(z.valid,'Invalid ideal baseline.');
    if k<=2, assert(z.T(3)<=A.diesel_otto_Tmax_K,'Baseline exceeds piston temperature screen.'); end
    base{k}=z; eta(k)=z.eta; qin(k)=z.qin; qout(k)=z.qout; work(k)=z.work;
    ii=(k-1)*4+(1:4); Tstate(ii)=z.T(:); Pstate(ii)=z.P(:); Vstate(ii)=z.v(:); sstate(ii)=z.s(:);
    assert(abs(z.eta-z.formula)<1e-10,'Ideal efficiency cross-check failed.');
    assert(abs(z.qin-z.qout-z.work)<1e-8,'Energy balance failed.');
end
% Equivalent ideal working-fluid throughput for 30 kW net cycle work;
% excludes mechanical/electrical losses. Not actual engine air mass flow.
Ideal = table(names,100*eta,qin,qout,work,loadkW./work,loadkW./eta, ...
    'VariableNames',{'Cycle','ThermalEfficiency_pct','HeatIn_kJkg','HeatOut_kJkg','NetWork_kJkg','IdealFlow_kg_s','IdealHeatInput_kW'});
States = table(repelem(names,4),repmat((1:4)',3,1),Tstate,Pstate,Vstate,sstate, ...
    'VariableNames',{'Cycle','State','Temperature_K','Pressure_kPa','SpecificVolume_m3kg','RelativeEntropy_kJkgK'});
disp(Ideal); disp(States);
writetable(Ideal,fullfile(O,'Ideal_Baseline.csv')); writetable(States,fullfile(O,'Ideal_States.csv'));

%% 3. Parametric studies and constrained ideal optimization
% Each cycle uses a two-dimensional grid from the CycleSweeps Excel sheet.
% Maximize efficiency and net specific work separately (different objectives).
opt = zeros(3,8);
for k=1:3
    row=S(strcmpi(string(S.Cycle),names(k)),:);
    assert(height(row)==1,'Missing or duplicate cycle sweep.');
    x=linspace(row.XMin,row.XMax,row.XPoints); y=linspace(row.YMin,row.YMax,row.YPoints);
    em=nan(numel(y),numel(x)); wm=em;
    for i=1:numel(y)
        for j=1:numel(x)
            z=cycle(names(k),x(j),y(i),A);
            if z.valid && (k==3 || z.T(3)<=A.diesel_otto_Tmax_K)
                em(i,j)=100*z.eta; wm(i,j)=z.work;
            end
        end
    end
    [me,ie,je]=finiteMax(em); [mw,iw,jw]=finiteMax(wm);
    opt(k,:)=[me,x(je),y(ie),mw,x(jw),y(iw),wm(ie,je),em(iw,jw)];
    figure('Name',char(names(k)+" sweep"),'Color','w','Position',[80 80 1100 440]);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    nexttile; heatMap(x,y,em); hold on; plot(x(je),y(ie),'kp','MarkerFaceColor','w','MarkerSize',13);
    xlabel(string(row.XAxis),'Interpreter','none'); ylabel(string(row.YAxis),'Interpreter','none'); title('Ideal efficiency (%)');
    nexttile; heatMap(x,y,wm); hold on; plot(x(jw),y(iw),'kp','MarkerFaceColor','w','MarkerSize',13);
    xlabel(string(row.XAxis),'Interpreter','none'); ylabel(string(row.YAxis),'Interpreter','none'); title('Net specific work (kJ/kg)');
    sgtitle(names(k)+" | Parameter sweep (star = maximum)");
    saveFigure(gcf,O,sprintf('Fig%02d_%s_Sweep',k,char(names(k))));
    [xx,yy]=meshgrid(x,y);
    gridTable=table(xx(:),yy(:),em(:),wm(:),'VariableNames',{'ParameterX','ParameterY','Efficiency_pct','Work_kJkg'});
    writetable(gridTable,fullfile(O,char(names(k)+"_Sweep.csv")));
end
Optimum=table(names,opt(:,1),opt(:,2),opt(:,3),opt(:,4),opt(:,5),opt(:,6),opt(:,7),opt(:,8), ...
    'VariableNames',{'Cycle','BestEta_pct','EtaOptX','EtaOptY','BestWork_kJkg','WorkOptX','WorkOptY','WorkAtEtaOpt_kJkg','EtaAtWorkOpt_pct'});
disp(Optimum); writetable(Optimum,fullfile(O,'Ideal_Optimization.csv'));

%% 4. Ideal P-v and T-s diagrams
figure('Name','Ideal cycle diagrams','Color','w','Position',[50 50 1250 750]);
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
for k=1:3
    z=base{k}; [vv,pp,tt,ss]=cyclePath(names(k),z,A);
    nexttile(k); plot(vv,pp,'LineWidth',1.7); hold on; plot(z.v,z.P,'ko','MarkerFaceColor','w'); grid on;
    for i=1:4, text(z.v(i),z.P(i),sprintf('  %d',i)); end
    xlabel('Specific volume (m^3/kg)'); ylabel('Pressure (kPa)'); title(names(k)+" P-v");
    nexttile(k+3); plot(ss,tt,'LineWidth',1.7); hold on; plot(z.s,z.T,'ko','MarkerFaceColor','w'); grid on;
    for i=1:4, text(z.s(i),z.T(i),sprintf('  %d',i)); end
    xlabel('Relative entropy (kJ/kg K)'); ylabel('Temperature (K)'); title(names(k)+" T-s");
end
sgtitle('Air-standard thermodynamic cycles (not measured engine diagrams)'); saveFigure(gcf,O,'Fig04_Ideal_Cycles');

%% 5. Actual generator comparison at common electrical demand
% Gasoline: estimate at assumed LHV electrical efficiency, not measured data.
% Diesel: interpolate published prime fuel curve, never extrapolate.
% C30: manufacturer full-load data only; no part-load prediction.
assert(loadkW<=G.rated_kW,'Gasoline nominal rating below required load.');
loadPoints=K.prime_kW*C.LoadFraction; rates=C.Fuel_Lph;
[loadPoints,ix]=sort(loadPoints); rates=rates(ix);
assert(all(diff(loadPoints)>0) && all(rates>0));
assert(loadkW>=min(loadPoints) && loadkW<=max(loadPoints),'Load outside diesel fuel curve.');
assert(abs(loadkW-B.rated_kW)<1e-9,'C30 data are valid only at nominal full load.');
fuelG = loadkW*MJ_kWh/(G.full_load_efficiency_assumed*LHVg); % gal/h
fuelD_L = interp1(loadPoints,rates,loadkW,'linear'); fuelD=fuelD_L/L_gal; % gal/h
fuelN = B.fuel_input_HHV_MJ_h/HHVn; % scf/h
etaD = loadkW*MJ_kWh/(fuelD*LHVd);
etaN = B.efficiency_LHV;
assert(abs(MJ_kWh/B.heat_rate_LHV_MJ_kWh-etaN)<0.005,'C30 heat rate check failed.');
actualEta=[G.full_load_efficiency_assumed;etaD;etaN];
assert(all(actualEta>0 & actualEta<1));
fuelRate=[fuelG;fuelD;fuelN]; fuelAmount=fuelRate*hours;
unitPrice=[pg;pd;pn/1000]; ef=[F.gasoline_CO2_kg_gal;F.diesel_CO2_kg_gal;F.natural_gas_CO2_kg_scf];
cost=fuelAmount.*unitPrice; co2=fuelAmount.*ef;
% LHV electrical heat input based on electrical efficiency; C30 rate also rounded.
heatInput=loadkW./actualEta; nonElectric=heatInput-loadkW;
ratings=[G.rated_kW;K.prime_kW;B.rated_kW];
headroom=ratings-loadkW; derateLimit=1-loadkW./ratings;
reserveOK=ratings>=loadkW*(1+A.preferred_reserve_fraction);
dutyEvidence=logical([G.duty_verified;K.duty_verified;B.duty_verified]);
tankMargin=K.tank_L-fuelD_L*hours;
% Duty evidence is a preliminary screening flag, not approval for site operation.
status=["Assumed performance; duty unverified";"Published prime curve; confirm constant-load duty and site";"Published ISO full-load; site/islanding unverified"];
models=["Red Power 30 kW gasoline";"Rehlko 40REOZK4 3-phase";"Capstone C30 HP natural gas"];
Actual=table(names,models,ratings,headroom,100*actualEta,fuelRate,fuelAmount,["US gal";"US gal";"scf"],heatInput,nonElectric,cost,cost/E,co2,co2/E,100*derateLimit,reserveOK,dutyEvidence,status, ...
 'VariableNames',{'Cycle','Model','Rating_kW','Headroom_kW','ElectricalEfficiency_pct','FuelPerHour','TotalFuel','FuelUnit','FuelHeatInput_LHV_kW','NonElectricalEnergyRate_kW','FuelCost_USD','FuelCost_USD_kWh','DirectCO2_kg','DirectCO2_kg_kWh','MaxDerating_pct','ReserveScreenPass','DutyEvidence','DataStatus'});
disp(Actual); writetable(Actual,fullfile(O,'Generator_Comparison.csv'));
fprintf('Diesel tank: %.1f L nominal | %.1f L required | %.1f L remaining | %.1f h theoretical runtime\n',K.tank_L,fuelD_L*hours,tankMargin,K.tank_L/fuelD_L);
fprintf('C30 inlet pressure: %.0f to %.0f psig. Confirm fuel supply and islanding.\n',B.min_inlet_psig,B.max_inlet_psig);
fprintf('Gasoline numbers are assumption-based, not vendor fuel data.\n');

%% 6. Performance, fuel-cost and emissions plots
% Hatched bars are not needed: gasoline uses a distinct color and an explicit label.
labels={'Otto (est.)','Diesel','Brayton (ISO)'};
figure('Name','Generator comparison','Color','w','Position',[70 100 1200 430]);
tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile; comparisonBar(100*actualEta,labels); ylabel('Electrical efficiency (%)'); title('LHV efficiency');
nexttile; comparisonBar(cost,labels); ylabel('Fuel cost (USD)'); title(sprintf('%.0f-hour fuel cost',hours));
nexttile; comparisonBar(co2,labels); ylabel('Direct CO_2 (kg)'); title('Combustion emissions');
sgtitle('Gasoline = estimated; diesel = interpolated; C30 = nominal ISO'); saveFigure(gcf,O,'Fig05_Real_Performance');
figure('Name','Diesel load curve','Color','w','Position',[90 90 1050 440]);
q=linspace(min(loadPoints),max(loadPoints),200); f=interp1(loadPoints,rates,q,'linear');
etaq=100*q*MJ_kWh./((f/L_gal)*LHVd);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; plot(q,f,'LineWidth',1.7); hold on; plot(loadPoints,rates,'ko','MarkerFaceColor','k'); plot(loadkW,fuelD_L,'rp','MarkerSize',12,'MarkerFaceColor','r'); grid on;
xlabel('Electrical load (kW)'); ylabel('Fuel rate (L/h)'); title('Published prime fuel curve'); legend('Interpolation','Datasheet','Required load','Location','northwest');
nexttile; plot(q,etaq,'LineWidth',1.7); hold on; plot(loadkW,100*etaD,'rp','MarkerSize',12,'MarkerFaceColor','r'); grid on;
xlabel('Electrical load (kW)'); ylabel('LHV electrical efficiency (%)'); title('Derived diesel efficiency'); saveFigure(gcf,O,'Fig06_Diesel_Load');
writetable(table(q(:),f(:),etaq(:),'VariableNames',{'Load_kW','Fuel_Lph','Efficiency_pct'}),fullfile(O,'Diesel_Load_Curve.csv'));

%% 7. Sensitivity analysis and outage duration scenarios
% Sweep individual fuel prices one at a time (other prices held at baseline).
change=linspace(-A.price_sensitivity_fraction,A.price_sensitivity_fraction,61)';
costSweep=(1+change)*cost';
% Gasoline efficiency uncertainty; no fuel curve available.
gEff=linspace(G.efficiency_low_assumed,G.efficiency_high_assumed,61)';
gVolume=E*MJ_kWh./(gEff*LHVg); gCost=gVolume*pg; gCO2=gVolume*F.gasoline_CO2_kg_gal;
figure('Name','Cost sensitivities','Color','w','Position',[90 90 1100 460]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; plot(100*change,costSweep,'LineWidth',1.7); grid on; xlabel('Own fuel price change (%)'); ylabel('Outage fuel cost (USD)'); title('Fuel price sensitivity'); legend(labels,'Location','best');
nexttile; plot(100*gEff,gCost,'LineWidth',1.7); hold on; yline(cost(2),'--','Diesel'); yline(cost(3),'--','C30 ISO'); grid on;
xlabel('Assumed gasoline electrical efficiency (%)'); ylabel('Outage fuel cost (USD)'); title('Gasoline uncertainty at baseline prices'); saveFigure(gcf,O,'Fig07_Cost_Sensitivity');
writetable(table(100*change,costSweep(:,1),costSweep(:,2),costSweep(:,3),'VariableNames',{'PriceChange_pct','GasolineCost_USD','DieselCost_USD','GasCost_USD'}),fullfile(O,'Price_Sensitivity.csv'));
writetable(table(100*gEff,gVolume,gCost,gCO2,'VariableNames',{'AssumedEta_pct','Fuel_gal','Cost_USD','CO2_kg'}),fullfile(O,'Gasoline_Uncertainty.csv'));
% Duration is evaluated up to the required outage; rates are held constant.
t=linspace(0,hours,97)'; cumFuel=t*fuelRate'; cumCost=t*(fuelRate.*unitPrice)'; cumCO2=t*(fuelRate.*ef)';
figure('Name','Outage duration','Color','w','Position',[70 90 1100 440]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; plot(t,cumCost,'LineWidth',1.7); grid on; xlabel('Outage duration (h)'); ylabel('Cumulative fuel cost (USD)'); legend(labels,'Location','northwest');
nexttile; plot(t,cumCO2,'LineWidth',1.7); grid on; xlabel('Outage duration (h)'); ylabel('Cumulative direct CO_2 (kg)'); legend(labels,'Location','northwest'); saveFigure(gcf,O,'Fig08_Outage_Duration');
writetable(table(t,cumFuel(:,1),cumFuel(:,2),cumFuel(:,3),cumCost(:,1),cumCost(:,2),cumCost(:,3),cumCO2(:,1),cumCO2(:,2),cumCO2(:,3), ...
 'VariableNames',{'Hour','Gasoline_gal','Diesel_gal','NaturalGas_scf','GasolineCost_USD','DieselCost_USD','GasCost_USD','GasolineCO2_kg','DieselCO2_kg','GasCO2_kg'}),fullfile(O,'Outage_Duration.csv'));

%% 8. Practical feasibility and engineering recommendation
% Generic derating is a screening scenario, not a manufacturer altitude curve.
d=linspace(0,A.site_derate_max_fraction,101)'; available=(1-d)*ratings';
figure('Name','Capacity screening','Color','w','Position',[100 100 850 490]);
plot(100*d,available,'LineWidth',1.8); hold on; yline(loadkW,'k--','Required load');
yline(loadkW*(1+A.preferred_reserve_fraction),'k:','Preferred capacity'); grid on;
xlabel('Assumed site derating (%)'); ylabel('Available electrical capacity (kW)'); title('Nameplate capacity sensitivity (not site-specific curves)'); legend(labels,'Location','best'); saveFigure(gcf,O,'Fig09_Capacity_Screen');
writetable(table(100*d,available(:,1),available(:,2),available(:,3),'VariableNames',{'Derate_pct','Gasoline_kW','Diesel_kW','C30_kW'}),fullfile(O,'Derating_Sensitivity.csv'));
%% 9. Numerical verification and reproducible outputs
% Independently reconstruct diesel linear interpolation between bracketing points.
lo=find(loadPoints<=loadkW,1,'last'); hi=find(loadPoints>=loadkW,1,'first');
if lo==hi, manual=rates(lo); else, manual=rates(lo)+(loadkW-loadPoints(lo))*(rates(hi)-rates(lo))/(loadPoints(hi)-loadPoints(lo)); end
assert(abs(fuelD_L-manual)<1e-9,'Diesel interpolation failed.');
assert(max(abs(heatInput-nonElectric-loadkW))<1e-9,'Electrical energy balance failed.');
assert(max(abs(cumCost(end,:)'-cost))<1e-8,'Cumulative cost check failed.');
assert(max(abs(cumCO2(end,:)'-co2))<1e-8,'Cumulative emissions check failed.');
assert(abs(E-loadkW*hours)<1e-10,'Energy demand check failed.');
fprintf('\nAll mathematical consistency checks passed.\nOutput location: %s\n',O);

%% 10. Command Window decision summary and recommendations
% Rank modeled fuel cost, LHV efficiency and direct CO2 separately.
% All price calculations use Excel inputs; no new fuel prices are hardcoded.
% Preliminary feasibility screening is separate from the economic ranking.
[~,costOrder]=sort(cost,'ascend');
[~,effOrder]=sort(actualEta,'descend');
[~,co2Order]=sort(co2,'ascend');
[~,idealOrder]=sort(eta,'descend');
shortNames={'Gasoline (estimated)','Diesel (interpolated)','Natural gas (ISO)'};
fuelUnits={'gal','gal','scf'};

fprintf('\n==============================================================\n');
fprintf('              ME 401 | FINAL GENERATOR COMPARISON\n');
fprintf('==============================================================\n');
fprintf('Electrical demand: %.2f kW for %.2f hours = %.2f kWh\n',loadkW,hours,E);
fprintf('Preferred capacity: %.2f kW (%.0f%% reserve)\n',loadkW*(1+A.preferred_reserve_fraction),100*A.preferred_reserve_fraction);
fprintf('\nFuel prices from Excel:\n');
fprintf('Gasoline $%.3f/gal | Diesel $%.3f/gal | Natural gas $%.2f/1000 scf\n',pg,pd,pn);
fprintf('\n%-23s %10s %11s %12s %10s\n','Generator','Eff. (%)','Fuel cost $','CO2 (kg)','$/kWh');
for k=1:3
    fprintf('%-23s %10.2f %11.2f %12.2f %10.3f\n',shortNames{k},100*actualEta(k),cost(k),co2(k),cost(k)/E);
end
fprintf('\nFuel required and nominal capacity margin:\n');
for k=1:3
    fprintf('%-23s %10.2f %-4s | %+5.1f kW margin\n',shortNames{k},fuelAmount(k),fuelUnits{k},headroom(k));
end
fprintf('\n--- COST RANKING (fuel only) ---\n');
for k=1:3
    j=costOrder(k);
    fprintf('%d. %s: $%.2f per outage ($%.2f/h)\n',k,shortNames{j},cost(j),cost(j)/hours);
end
fprintf('Lowest modeled fuel cost: %s.\n',shortNames{costOrder(1)});
fprintf('Savings vs next-lowest cost: $%.2f (%.1f%%).\n',cost(costOrder(2))-cost(costOrder(1)),100*(1-cost(costOrder(1))/cost(costOrder(2))));
fprintf('Natural gas vs diesel: $%.2f less if positive.\n',cost(2)-cost(3));

fprintf('\n--- EFFICIENCY AND EMISSIONS ---\n');
fprintf('Highest modeled electrical efficiency: %s (%.2f%% LHV).\n',shortNames{effOrder(1)},100*actualEta(effOrder(1)));
fprintf('Lowest modeled direct CO2: %s (%.2f kg per outage).\n',shortNames{co2Order(1)},co2(co2Order(1)));
fprintf('Highest ideal baseline cycle efficiency: %s (%.2f%%).\n',char(names(idealOrder(1))),100*eta(idealOrder(1)));
fprintf('Ideal efficiency is not actual generator efficiency.\n');

fprintf('\n--- PRICE SENSITIVITY AND BREAK-EVEN PRICES ---\n');
% Vary one fuel price at a time; hold the competing price and fuel use fixed.
for k=1:3
    fprintf('%-23s $%.2f to $%.2f with own fuel price +/-%.0f%%.\n',shortNames{k},min(costSweep(:,k)),max(costSweep(:,k)),100*A.price_sensitivity_fraction);
end
fprintf('Natural gas breaks even with diesel at $%.2f/1000 scf.\n',1000*cost(2)/fuelAmount(3));
fprintf('Natural gas breaks even with estimated gasoline at $%.2f/1000 scf.\n',1000*cost(1)/fuelAmount(3));
fprintf('Gasoline breaks even with diesel at $%.2f/gal (assumed gasoline efficiency).\n',cost(2)/fuelAmount(1));
fprintf('Diesel breaks even with natural gas at $%.2f/gal.\n',cost(3)/fuelAmount(2));
fprintf('At these price thresholds the two fuel-only costs are equal.\n');
fprintf('Gasoline cost range from efficiency uncertainty alone: $%.2f to $%.2f.\n',min(gCost),max(gCost));
fprintf('This range assumes %.1f%% to %.1f%% electrical efficiency.\n',100*min(gEff),100*max(gEff));

fprintf('\n--- PRACTICAL FEASIBILITY ---\n');
% DutyEvidence is a screening input, not proof of constant-duty operation.
prelimOK=reserveOK & dutyEvidence & (ratings>=loadkW);
prelimOK(2)=prelimOK(2) && tankMargin>=0;
for k=1:3
    fprintf('%-23s maximum derating before load shortfall: %.2f%%\n',shortNames{k},100*derateLimit(k));
end
fprintf('Diesel nominal tank: %.1f L | required: %.1f L | margin: %.1f L\n',K.tank_L,fuelD_L*hours,tankMargin);
fprintf('C30 needs %.0f-%.0f psig gas pressure; no nominal reserve at 30 kW.\n',B.min_inlet_psig,B.max_inlet_psig);
fprintf('Gasoline duty and measured fuel consumption are unverified.\n');

fprintf('\n--- ENGINEERING RECOMMENDATION ---\n');
if any(prelimOK)
    feasible=find(prelimOK);
    [~,j]=min(cost(feasible)); pick=feasible(j);
    fprintf('Recommended for further backup-power evaluation: %s.\n',char(models(pick)));
    fprintf('It passes the preliminary reserve, duty-evidence and applicable fuel-storage screens.\n');
    fprintf('Modeled outage fuel cost: $%.2f; direct CO2: %.2f kg.\n',cost(pick),co2(pick));
else
    fprintf('No candidate passes all preliminary feasibility screens.\n');
end
if costOrder(1)==3
    fprintf('For lowest fuel cost, evaluate a larger or adequately derated natural-gas turbine.\n');
    fprintf('Verify gas supply during outages, pressure, startup/islanding and installed cost.\n');
elseif costOrder(1)==1
    fprintf('For lowest modeled fuel cost, verify gasoline duty rating and fuel curve before selection.\n');
else
    fprintf('Diesel also has the lowest modeled fuel-only cost under the current inputs.\n');
end
fprintf('Before purchase, verify site derating, constant-load duty, starting loads and usable fuel storage.\n');
fprintf('Costs exclude equipment, installation, maintenance, fixed fees, delivery and gas compression.\n');
fprintf('Emissions are direct combustion CO2, not lifecycle emissions.\n');
fprintf('All mathematical consistency checks passed.\n');
fprintf('Figures and CSV tables: %s\n',O);
fprintf('==============================================================\n');

%% Local functions (keep at the end of the Live Script)
function a=readInputs(file,sheet)
    t=readtable(file,'Sheet',sheet);
    assert(isnumeric(t.Value),'Expected numeric Value column in %s.',file);
    a=struct();
    for j=1:height(t)
        key=char(string(t.Parameter(j)));
        assert(isvarname(key) && ~isfield(a,key),'Bad/duplicate parameter: %s',key);
        assert(isfinite(t.Value(j)),'Missing numeric value: %s',key);
        a.(key)=t.Value(j);
    end
end
function p=priceOf(t,name)
    idx=strcmpi(string(t.Fuel),name); assert(nnz(idx)==1,'Missing/duplicate price.'); p=t.Price(idx);
end
function z=cycle(name,x,y,A)
    g=A.gamma_air; R=A.R_air_kJ_kgK; cv=R/(g-1); cp=g*cv;
    T1=A.T1_K; P1=A.P1_kPa; T=zeros(1,4); P=T; T(1)=T1; P(1)=P1;
    switch char(name)
        case 'Otto'
            T(2)=T1*x^(g-1); P(2)=P1*x^g;
            T(3)=T(2)+y/cv; P(3)=P(2)*T(3)/T(2);
            T(4)=T(3)/x^(g-1); P(4)=P(3)/x^g;
            qi=cv*(T(3)-T(2)); qo=cv*(T(4)-T1); formula=1-x^(1-g);
            geometric=x>1 && y>0;
        case 'Diesel'
            T(2)=T1*x^(g-1); P(2)=P1*x^g;
            T(3)=T(2)*y; P(3)=P(2);
            T(4)=T(3)*(y/x)^(g-1); P(4)=P(3)*(y/x)^g;
            qi=cp*(T(3)-T(2)); qo=cv*(T(4)-T1);
            formula=1-(y^g-1)/(g*x^(g-1)*(y-1)); geometric=x>1 && y>1 && y<x;
        case 'Brayton'
            ex=(g-1)/g; T(2)=T1*x^ex; P(2)=P1*x;
            T(3)=y; P(3)=P(2); T(4)=T(3)/x^ex; P(4)=P1;
            qi=cp*(T(3)-T(2)); qo=cp*(T(4)-T1); formula=1-x^(-ex); geometric=x>1;
        otherwise, error('Unknown cycle.');
    end
    w=qi-qo; et=w/qi; v=R*T./P; s=cp*log(T/T1)-R*log(P/P1);
    valid=geometric && all(isfinite([T,P,et])) && all(T>0) && all(P>0) && qi>0 && qo>0 && w>0 && et>0 && et<1 && abs(et-formula)<1e-9;
    z=struct('T',T,'P',P,'v',v,'s',s,'qin',qi,'qout',qo,'work',w,'eta',et,'formula',formula,'valid',valid);
end
function [vv,pp,tt,ss]=cyclePath(name,z,A)
    % Reconstruct reversible process paths rather than straight state connectors.
    g=A.gamma_air; R=A.R_air_kJ_kgK; cp=g*R/(g-1);
    vv=[]; pp=[]; tt=[]; ss=[];
    for k=1:4
        j=mod(k,4)+1;
        if k==1 || k==3
            v=linspace(z.v(k),z.v(j),80); p=z.P(k)*(z.v(k)./v).^g;
        elseif (k==2 && name~="Otto") || (k==4 && name=="Brayton")
            v=linspace(z.v(k),z.v(j),80); p=ones(size(v))*z.P(k);
        else
            p=linspace(z.P(k),z.P(j),80); v=ones(size(p))*z.v(k);
        end
        T=p.*v/R; s=cp*log(T/z.T(1))-R*log(p/z.P(1));
        vv=[vv,v]; pp=[pp,p]; tt=[tt,T]; ss=[ss,s]; %#ok<AGROW>
    end
end
function [m,i,j]=finiteMax(a)
    b=a; b(~isfinite(b))=-Inf; [m,idx]=max(b(:)); assert(isfinite(m),'No valid sweep points.'); [i,j]=ind2sub(size(a),idx);
end
function heatMap(x,y,z)
    im=imagesc(x,y,z); set(im,'AlphaData',isfinite(z)); axis xy; set(gca,'Color',[0.88 0.88 0.88]); colorbar;
end
function comparisonBar(v,labels)
    b=bar(v,'FaceColor','flat'); b.CData=[0.76 0.48 0.17;0.12 0.38 0.62;0.13 0.58 0.48];
    set(gca,'XTick',1:3,'XTickLabel',labels); xtickangle(15); grid on; ylim([0,max(v)*1.22]);
    for j=1:3, text(j,v(j),sprintf('%.2f',v(j)),'HorizontalAlignment','center','VerticalAlignment','bottom'); end
end
function saveFigure(fig,folder,name)
    exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',180);
end
