function[U,V,A]=newmark_method(t,K,M,C)
//
////////////////////////////////////////////////////////////////////////////////
//Newmark direct time integration method
//Implementation based on the course notes: 'Direct Time Integration Methods'
//Input variables: initial time, final time and time step size,
//t0, tf, dt, mass (M), stiffness (K) and damping (C) matrices
//Output variables: vectors of times, displacements, velocities and
//accelerations: t, U, V and A.
////////////////////////////////////////////////////////////////////////////////
// CGF-12-2026
////////////////////////////////////////////////////////////////////////////////

//Dimensioning and initialization of vectors and matrices
nt1=size(t);
nt=nt1(1,2);
ngdl1=size(K(:,1));
ngdl=ngdl1(1,1);
//
U=zeros(ngdl,nt);
V=zeros(ngdl,nt);
A=zeros(ngdl,nt);
Keff=zeros(ngdl,ngdl);
F=ones(ngdl,1);
Feff=ones(ngdl,1);

//Newmark parameters
beta_N=1/4;
gamma_N=1/2;
//
dt=t(2)-t(1);
a0=1/beta_N/dt^2;
a1=gamma_N/beta_N/dt;
a2=1/beta_N/dt;
a3=1/(2*beta_N)-1;
a4=gamma_N/beta_N-1;
a5=dt/2*(gamma_N/beta_N-2);
a6=dt*(1-gamma_N);
a7=gamma_N*dt;
//
//Initial conditions
U(1,1)=0;
U(2,1)=0;
U(3,1)=0;
//External force intensity and frequency
Fo=1;
wf=1;
//
//Effective stiffness matrix (constant, not a function of t) - inverse
Keff=K+a0*M+a1*C;
inv_Keff=Keff^-1;
//Time loop
for ti=2:nt
    F=zeros(ngdl,1);
    F(3)=Fo*sin(wf*t(ti));
    Feff=F+M*(a0*U(:,ti-1)+a2*V(:,ti-1)+a3*A(:,ti-1))+...
             C*(a1*U(:,ti-1)+a4*V(:,ti-1)+a5*A(:,ti-1));
    //Computation of the displacement vector
    U(:,ti)=(Feff'*inv_Keff)';
    //Update of acceleration and velocity vectors
    A(:,ti)=a0*(U(:,ti)-U(:,ti-1))-a2*V(:,ti-1)-a3*A(:,ti-1);
    V(:,ti)=V(:,ti-1)+a6*A(:,ti-1)+a7*A(:,ti);
end

endfunction
