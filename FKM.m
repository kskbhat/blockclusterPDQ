function[U,H] = FKM(X,m,c)
conv = 1e-6;
[n,p] = size(X); 
Jm = eye(n) - (1/n)*ones(n);
X = Jm*X/diag(std(X,1));
Y = rand(n,c);
for i = 1:n
    U(i,:) = Y(i,:)/sum(Y(i,:));
end
for r = 1:c
    for j=1:p
        H(r,j) = ((U(:,r).^m)'*X(:,j))/sum((U(:,r).^m));
    end
end
for i = 1:n
    for r = 1:c
	    D(i,r) = sum((X(i,:) - H(r,:)).^2);
    end
end
iter = 0;
Uold = U + 1;
while sum(sum((Uold-U).^2)) > conv
    Uold = U;
    iter = iter+1;
    for r = 1:c;
        for j = 1:p
            H(r,j) = ((U(:,r).^m)'*X(:,j))/sum((U(:,r).^m));
        end
    end
    for i = 1:n
        for r = 1:c
            D(i,r) = sum((X(i,:)-H(r,:)).^2);
        end
    end
    for i = 1:n
        SUM(i) = 0;
        for r = 1:c
            SUM(i) = SUM(i) + (1/(D(i,r))).^(1/(m-1));
        end
    end
    for i = 1:n
        for r = 1:c
            U(i,r) = (1/(D(i,r))).^(1/(m-1))/SUM(i);
        end
    end
end