% LEMKE Solves the standard Linear Complementarity Problem (LCP).
% The LCP is defined as:
%   M*z + q >= 0,  z >= 0,  z'*(M*z+q) = 0.
% Usage:
%   [z,err]=lemke_en(M,q,z0);
% Input z0 is used to define the initial basis. It can be either an
% initial guess of the solution, or a 0/1 vector where 1 indicates that
% the corresponding z(i) is assumed to be nonzero in the solution.
% For example, passing z=[1.5;0;2.2] is equivalent to passing z=[1;0;1].
% If z0 is omitted, the origin is used as the initial basis.
% Return value err indicates solver status:
%   0: solution found
%   1: maximum iteration count exceeded
%   2: unbounded ray encountered (ray termination)
%   3: initial basis cannot be constructed -- try a different z0
% If only one output is requested (nargout==1), error information is shown
% as warnings/messages.
% Algorithm notes:
%   Uses a modified Lemke algorithm (complementary pivoting method).
%   This implementation allows a user-defined initial basis; if no initial
%   solution vector is provided, it uses an all-ones covering ray.

% Copyright (c) 1997-2002, Paul L. Fackler & Mario J. Miranda
% paul_fackler@ncsu.edu, miranda.4@osu.edu

function [z,err,iter] = lemke_en(M,q,z0)

n = length(q);

if nargin<4, ineqind=ones(n,1); end
if nargin<3, z0=[]; end

if ~isequal(size(M),[n n])
    error('Matrices are not compatible');
end

zer_tol = 1e-12;
piv_tol = 1e-12;
maxiter = min(1000,50*n);
maxiter = max(1000,50*n);
err=0;

% Trivial solution case
if all(q>=0)
    z=zeros(n,1); iter=-1;return;
end

% Initialization
% (All variables are pre-initialized with required dimensions)
z = zeros(2*n,1);
j=zeros(n,1);
iter=0;
theta=0;
ratio=0;
leaving=0;
Be=ones(n,1);
x=q;
bas=zeros(n,1);
nonbas=zeros(n,1);

t = 2*n+1;      % Artificial variable index
entering=t;     % First entering variable

% Determine initial basis
if isempty(z0)
    bas=[];
    nonbas=(1:n)';
else
    bas=find(z0>0);
    nonbas=find(z0<=0);
end

B=spalloc(n,n,nnz(M));       % Allocate sparse storage for B
B=-speye(n);

% Compute initial values
if ~isempty(bas)
    B=[M(:,bas) B(:,nonbas)];
    if condest(B)>1e16        z=[]; err=3; return
    end
    x=-(B\q);
end

% Check whether the initial basis already gives a solution
if all(x>=0)
    z(bas)=x(1:length(bas));
    z=z(1:n);
    return
end

% Determine initial leaving variable
[tval,lvindex]=max(-x);
bas=[bas;(n+nonbas)];
leaving=bas(lvindex);

bas(lvindex)=t;       % Pivot artificial variable into the basis

U=x<0;
%U=ones(n,1);         % Alternative artificial vector
Be=-(B*U);
x=x+tval*U;
x(lvindex)=tval;
B(:,lvindex)=Be;

% Main iterations begin here
for iter=1:maxiter
    % Check for completion; otherwise determine next entering variable
    if (leaving == t) break
    elseif (leaving <= n)
        entering = n+leaving;
        Be=zeros(n,1); Be(leaving)=-1;
    else
        entering = leaving - n;
        Be = M(:,entering);
    end
    d = B\Be;
   
    % Find the new leaving variable
    j=find(d>piv_tol);                  % Indices with d>0
    if isempty(j)                       % No feasible pivot -- ray termination
        err=2;
        break
    end
    theta=min((x(j)+zer_tol)./d(j));    % Minimum ratio test (d>0 only)
    j=j(find((x(j)./d(j))<=theta));     % Indices achieving minimum ratio
    lvindex=find(bas(j)==t);            % Check whether artificial variable is among them
    if ~isempty(lvindex)                % Always use artificial if possible
        lvindex=j(lvindex);
    else                                % Otherwise pick among largest d
        [theta,lvindex]=max(d(j));          
        lvindex=find(d(j)==theta);
        lvindex=ceil(length(lvindex)*rand(1,1));  % If multiple, choose randomly
        lvindex=j(lvindex);
    end
    leaving=bas(lvindex);

    % Perform pivot
    ratio=x(lvindex)./d(lvindex);
    x = x - ratio*d;
    x(lvindex) = ratio;
    B(:,lvindex) = Be;
    bas(lvindex) = entering;
end
% End of iterations
if iter>=maxiter & leaving~=t err=1; end

% iter

z(bas) = x; z = z(1:n);

% Show warning message if no error code output was requested
if nargout<2 & err~=0
    s='Warning: solution not found - ';
    if err==1
        disp([s 'Iterations exceeded limit']);
    elseif err==2
        disp([s 'Unbounded ray']);
    elseif err==3
        disp([s 'Initial basis infeasible']);
    end
end
