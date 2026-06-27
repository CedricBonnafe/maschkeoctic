// We first define the group G31 over the field K5=Q(i,sqrt{5})

K<i>:=CyclotomicField(4);
PK<T>:=PolynomialRing(K);
K5<r5>:=NumberField(T^2-5);
S4:=SymmetricGroup(4);

s1:=PermutationMatrix(K5,S4 ! (1,2));
s2:=PermutationMatrix(K5,S4 ! (2,3));
s3:=PermutationMatrix(K5,S4 ! (1,2));
s3[1][2]:=-i;
s3[2][1]:=i;
s4:=(1/2)*Matrix(K5,4,4,[1 , -1 , -1 , -1,
-1 , 1 , -1 , -1,
-1 , -1 , 1 , -1,
-1 , -1 , -1 , 1]);
s5:=DiagonalMatrix(K5,[-1,1,1,1]);
G31:=MatrixGroup<4,K5 | [s1,s2,s3,s4,s5]>;
Order(G31);  // 46080

// We then define the Maschke octic in P^3(K5)

R:=InvariantRing(G31);
P<x,y,z,t>:=PolynomialRing(R);
P3:=Proj(P);
f1:=InvariantsOfDegree(G31,8)[1];
f1:=f1/Coefficients(f1)[1];
f1;  

// x^8 + 14*x^4*y^4 + 14*x^4*z^4 + 14*x^4*t^4 
// + 168*x^2*y^2*z^2*t^2 + y^8 + 14*y^4*z^4 
// + 14*y^4*t^4 + z^8 + 14*z^4*t^4 + t^8

M:=Scheme(P3,f1);  // Maschke surface
IsNonSingular(M); // true

// We then define the line L_192

gens:=[(i+1)*(r5+1)*x-2*(y+z),2*(y-z)+(i-1)*(r5+1)*t];
L192:=Scheme(P3,gens);
IsSubscheme(L192,M);  // true

// Next, we define the subgroup G of G_31
// We check that it is indeed a subgroup of G_31

a:=(1-i)/2*Matrix(K5,4,4,[
[1,0,0,1],
[0,1,1,0],
[0,-1,1,0],
[1,0,0,-1]]);
b:=Matrix(K5,4,4,[
[0,0,-1,0],
[-1,0,0,0],
[0,1,0,0],
[0,0,0,1]]);
G:=MatrixGroup<4,K5 | a,b>;

a in G31; // true
b in G31; // true

Order(G); // 1152

// We compute the G-orbit of L_192

Omega96:=[Scheme(P3,[gens[1]^g,gens[2]^g]) : g in G]; 
Omega96:=Set(Omega96);
Omega96:=[L : L in Omega96];
# Omega96; // 96

// safety check

Set([IsSubscheme(L,M) : L in Omega96]);  // {true}

// We finally check that L \cap L' is empty for L \neq L' in \Omega_96

res:=[];
for j in [1..96] do
  for k in [j+1..96] do
    res:=res cat [Dimension(Omega96[j] meet Omega96[k])];
  end for;
end for;
Set(res); // {-1} 



