function[U,V,A]=central_difference(t,K,M,C)
//
////////////////////////////////////////////////////////////////////////////////
//Direct time integration method: central difference
//Implementation based on the course notes: 'Direct Time Integration Methods'
//Input variables: initial time, final time and time step size,
//t0, tf, dt, mass (M), stiffness (K) and damping (C) matrices
//Output variables: vectors of times, displacements, velocities and
//accelerations: t, U, V and A.
////////////////////////////////////////////////////////////////////////////////
// CGF-12-2026
////////////////////////////////////////////////////////////////////////////////
//
//Dimensioning and initialization of vectors and matrices
//t=[t0:dt:tf];
nt1=size(t);
nt=nt1(1,2);
ngdl1=size(K(:,1));
ngdl=ngdl1(1,1);
//
U=zeros(ngdl,nt);
V=zeros(ngdl,nt);
A=zeros(ngdl,nt);
Meff=zeros(ngdl,ngdl);
Feff=ones(ngdl,1);

dt=t(2)-t(1);
a0=1/dt^2;
a1=1/2/dt;
a2=2*a0;
a3=1/a2;
//
//Initial conditions
U(1,1)=0;
U(2,1)=0;
U(3,1)=0;
//
//External force intensity and frequency
Fo=1;
wf=1;
//
//Effective mass matrix (constant, not a function of t) - inverse
U(:,1)=U(:,2)-dt*V(:,2)+a3*A(:,2);
Meff=a0*M+a1*C;
inv_Meff=Meff^-1;
//
//Initial acceleration
//
//Time loop
for ti=3:nt
    tmasdt=ti;
    tt=ti-1;
    tmenosdt=ti-2;
    F=zeros(ngdl,1);
    F(3)=Fo*sin(wf*t(ti));
    //Effective load vector
    Feff=F-(K-a2*M)*U(:,tt)-(a0*M-a1*C)*U(:,tmenosdt);
    //Computation of the displacement vector
    U(:,tmasdt)=(Feff'*inv_Meff)';
    //Update of acceleration and velocity vectors
    A(:,tmasdt)=a0*(U(:,tmenosdt)-2*U(:,tt)+U(:,tmasdt));
    V(:,tmasdt)=a1*(-U(:,tmenosdt)+U(:,tmasdt));
end

endfunction
