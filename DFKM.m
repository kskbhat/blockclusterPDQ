function[Uopt,Vopt,Hopt,LFV] = DFKM(X,k,c,m,l,stand,RS,conv,maxit)
%
% usage
% [Uopt,Vopt,Hopt,LFV]=DFKM(X,3,2,2,1.5,1,10,10^-6,10^3);
%
% input
% X      data matrix
% k      number of clusters in unit partition
% c      number of clusters in variable partition
% m      fuzziness parameter for unit partition
% l      fuzziness parameter for variable partition
% stand  =1 if standardization required
% RS     number of random starts (first starting point: FKM solutions)
% conv   convergence criterion (eg 10^-6)
% maxit  maximum number of iterations (eg 10^3)
%
% output
% Uopt   unit membership degree matrix
% Vopt   variable membership degree matrix
% Hopt   prototype matrix
% LFV    loss function values upon convergence
%

% set-up
[n,p] = size(X); 
fopt = Inf;
LFV = zeros(RS,1);

% standardization
if stand == 1
    Jm = eye(n) - (1/n)*ones(n);
    X = Jm*X/diag(std(X,1));
end

for rs = 1:RS
    % rational starting point
    if rs == 1
        [U,~] = FKM(X,m,k);
        [V,~] = FKM(X',l,c);
    % random starting point
    else
        U = rand(n,k);
        for i = 1:n
            U(i,:) = U(i,:)/sum(U(i,:));
        end
        V = rand(p,c);
        for j = 1:p
            V(j,:) = V(j,:)/sum(V(j,:));
        end
    end
    su = sum(U.^m);
    sv = sum(V.^l);
    H = diag(1./su)*(U.^m)'*X*(V.^l)*diag(1./sv);
    % loss function value
    f = fobj(X,H,U,V,m,l);
    fold = f + 2*conv;

    % iterative loop
    iter = 0;
    while and(abs(f - fold) > conv, iter < maxit)
        iter = iter + 1;
        fold = f;

        % update of U (V, H fixed)
        for i = 1:n
            uD = zeros(k,1);
            for g = 1:k
                dig = 0;
                for j = 1:p
                    for h = 1:c
                        dig = dig + (X(i,j)-H(g,h))^2*(V(j,h)^l); 
                    end
                end
                uD(g) = dig;
            end
            for g = 1:k
                U(i,g) = (1/uD(g))^(1/(m-1))/sum((1./uD).^(1/(m-1)));
            end
        end
        % update of V (U, H fixed)
        for j = 1:p
            vD = zeros(c,1);
            for h = 1:c
                djh = 0;
                for i = 1:n
                    for g = 1:k
                        djh = djh + (X(i,j)-H(g,h))^2*(U(i,g)^m);
                    end
                end
                vD(h) = djh;
            end
            for h = 1:c
                V(j,h) = (1/vD(h))^(1/(l-1))/sum((1./vD).^(1/(l-1)));
            end
        end
        
        % update of H (U, V fixed)
        su = sum(U.^m);
        sv = sum(V.^l);
        H = diag(1./su)*(U.^m)'*X*(V.^l)*diag(1./sv);
        
        % loss function value
        f = fobj(X,H,U,V,m,l);
    end
   
    LFV(rs) = f;
    % check optimal solution 
    if f < fopt
        fopt = f;
        Uopt = U;
        Vopt = V;
        Hopt = H;
    end
end