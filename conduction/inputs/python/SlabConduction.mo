// Dimensionless heat equation, nodal control volumes; not a calibrated TES model.
model SlabConduction
  parameter Integer N=100 "Number of intervals";
  parameter Real rightBoundary=0 "0: one-end; 1: two-end heating";
  Real T[N-1](each start=0, each fixed=true);
  Real T1,T2,T3,T4;
  Real interiorInventory;
  Real integratedFlux(start=0,fixed=true);
  Real balanceResidual;
equation
  der(T[1])=N*N*(1-2*T[1]+T[2]);
  for i in 2:N-2 loop
    der(T[i])=N*N*(T[i-1]-2*T[i]+T[i+1]);
  end for;
  der(T[N-1])=N*N*(T[N-2]-2*T[N-1]+rightBoundary);
  T1=T[div(N,5)]; T2=T[div(2*N,5)];
  T3=T[div(3*N,5)]; T4=T[div(4*N,5)];
  interiorInventory=sum(T)/N;
  der(integratedFlux)=N*(1+rightBoundary-T[1]-T[N-1]);
  balanceResidual=interiorInventory-integratedFlux;
  annotation(experiment(StartTime=0,StopTime=0.2,Interval=0.002,Tolerance=1e-10));
end SlabConduction;
