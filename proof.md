# Equality of the second PPT upper and lower programs for two qutrits

**Yaolong Shen · East China Normal University**  
Research draft for [Physics Commons PC-91589](https://github.com/OpenRSI-Foundation/physics-commons/issues/15775). Prepared with OpenAI GPT-6 via Codex and parallel research agents.

## Theorem

Write $\Gamma$ for partial transpose on the second factor of $\mathbb C^3\otimes\mathbb C^3$. Variables below are Hermitian. We write $A\succeq\pm B$ for the pair $A-B\succeq0$, $A+B\succeq0$. For every density matrix $\rho$,
$$
\begin{aligned}
 \chi_2(\rho)&=\min\{\operatorname{Tr}W:
 U\succeq\pm\rho^\Gamma,\quad V\succeq\pm U^\Gamma,\quad W\succeq\pm V^\Gamma\},\\
 \kappa_2(\rho)&=\min\{\operatorname{Tr}V:
 U\succeq\pm\rho^\Gamma,\quad V\succeq\pm U^\Gamma,\quad V^\Gamma\succeq0\}
\end{aligned}
$$
satisfy **$\kappa_2(\rho)=\chi_2(\rho)$**.

The proof adapts the shortening construction of [Song, Zong and Yang, arXiv:2611.12993v3](https://arxiv.org/pdf/2611.12993v3) (SZY), §§III–V. Their starting point is the third lower dual. In the second upper dual a matrix used as a positive input in their proof can be indefinite. We replace it by a positive input and deduct the cost from each certificate separately. The constants in the published uniform lower bounds alone would not justify this step.

## 1. Two dual comparisons

A feasible pair for $\kappa_2$ gives a triple of the same value by setting $W=V^\Gamma$. Hence $\chi_2\le\kappa_2$.

For the reverse direction the dual of $\kappa_2$ is
$$
 \sup\{\operatorname{Tr}(\rho^\Gamma D):
 H\succeq\pm D,\quad C\succeq0,\quad I-C^\Gamma\succeq\pm H^\Gamma\}.
 \tag{1}
$$
Indeed, use positive multipliers $A_+,A_-$ on $U\mp\rho^\Gamma$, $B_+,B_-$ on $V\mp U^\Gamma$, and $C$ on $V^\Gamma$. Subtract the five trace pairings from the primal objective. Vanishing coefficients of the unconstrained Hermitian variables give
$$
 A_++A_-=(B_+-B_-)^\Gamma=H,\qquad B_++B_-=I-C^\Gamma .
$$
Putting $D=A_+-A_-$ gives (1), and the sums and differences recover all multipliers. Here partial transpose is self-adjoint for the trace pairing. Taking $U=2I,V=3I$ is strictly feasible since $\|\rho^\Gamma\|_{\rm op}\le\|\rho^\Gamma\|_{\rm HS}=\|\rho\|_{\rm HS}\le1$. The objective is bounded below by zero. Finite-dimensional SDP strong duality by strict feasibility gives equality of (1) with $\kappa_2$, including singular $\rho$.

Fix any feasible $(D,H,C)$ of (1). We will find $X$ such that
$$
 0\preceq X\preceq C,\qquad X\preceq2I,\qquad
 P=I+(C+H-2X)^\Gamma\succeq0. \tag{2}
$$
Put $Y=C+H-X$. Then $Y\succeq\pm D$ and
$$
 I-X^\Gamma-Y^\Gamma=I-(C+H)^\Gamma\succeq0,\qquad
 I-X^\Gamma+Y^\Gamma=P.
$$
Thus $(D,Y^\Gamma,I-X)$ is feasible for the second lower dual. To see weak duality directly, if $A\succeq\pm B$ and $L\succeq\pm M$, then $\operatorname{Tr}AL\ge\operatorname{Tr}BM$ by adding the traces of $(A+B)(L-M)$ and $(A-B)(L+M)$. Apply this fact three times to any feasible lower triple to get
$$
 \operatorname{Tr}(\rho^\Gamma D)\le\operatorname{Tr}(UH)
 \le\operatorname{Tr}(UY)=\operatorname{Tr}(U^\Gamma Y^\Gamma)
 \le\operatorname{Tr}(V(I-X^\Gamma))
 =\operatorname{Tr}(V^\Gamma(I-X))\le\operatorname{Tr}W .
$$
The second inequality uses $U\succeq0$ and $C-X\succeq0$. This proves the theorem once (2) has been established.

## 2. Geometry and the small Schmidt coefficient

If $c=\|C\|_{\rm op}\le2$, take $X=C$. The last condition in (2) is part of (1). Otherwise choose a top unit eigenvector and absorb $\sqrt c$ into it, writing
$$
 C=C_0+E,\quad C_0=|r\rangle\langle r|,\quad E\succeq0,\quad EC_0=0,\quad
 r=x|00\rangle+y|11\rangle+t|22\rangle.
$$
We used local unitaries to choose a Schmidt basis. Conjugating $D,H,C$ by $U_A\otimes U_B$ conjugates their partial transposes by $U_A\otimes\overline{U_B}$, so we may return to the original basis after constructing $X$.

Let $M=C+H$. It is positive with $M^\Gamma\preceq I$. Consequently every normalized product expectation of $M$ is at most one, by conjugating the second factor of that product vector. Since $C_0\preceq M$,
$$
 1\ge x\ge y\ge t>0,\qquad 2<c=x^2+y^2+t^2\le2+t^2 .
$$
Also every entry of $H$ and $E$ has modulus at most one, by positivity and their diagonal bounds. We use
$$
 X=sC_0+\alpha E,\qquad 0\le\alpha\le s\le1,\qquad sc\le2,\qquad \beta=2s-1.
$$
Orthogonality of the supports and $\|E\|_{\rm op}\le c$ give the first two bounds in (2). The last becomes
$$
 P=I-\beta C_0^\Gamma+H^\Gamma+(1-2\alpha)E^\Gamma\succeq0. \tag{3}
$$

For $0<t\le1/640$ take $s=1-t$ and $\alpha=0$. Then $sc\le(1-t)(2+t^2)<2$. Apply [SZY, Lemma 3, equations (48)–(49)](https://arxiv.org/pdf/2611.12993v3#page=6) with their matrix $M$ equal to $H+E$. Its assumptions hold since $H+E\succeq0$ and $I-C_0^\Gamma-(H+E)^\Gamma=I-(C+H)^\Gamma\succeq0$. The conclusion is exactly (3), with strict positivity. This use of the boundary lemma needs no third-level dual variable.

## 3. Removing the missing positivity assumption

For $t\ge1/640$ we use the [numerical certificates of SZY](https://github.com/wei-song527/qutrit-ppt-cost/tree/482e41dfb6a325f00da84b2880bcff8eaf3f37dc/data). The following argument specifies the new inequality certified by [verify.py](verify.py), which reads only the three data files.

Let $T$ have columns $00,11,22$, followed by $ij+ji$ for $ij=01,02,12$, then $ij-ji$ in that order. Kets are abbreviated by their indices. Put $N=T^*T=\operatorname{diag}(1,1,1,2,2,2,2,2,2)$, $n_i=N_{ii}$ and $Z(A)=T^*A^\Gamma T$. A minus subscript denotes compression to the last three coordinates. In this basis $Z(C_0)$ is diagonal with entries $n_i$ times the corresponding entries in
$$
 (x^2,y^2,t^2,xy,xt,yt,-xy,-xt,-yt).
$$

The positive inputs used below, in the map names of SZY, are
$$
\begin{array}{c|c}
 AH,AHT,AE,AET & H,H^{\mathsf T},E,E^{\mathsf T}\\
 Q & N-Z(C_0)-Z(E)-Z(H)\\
 B & N-Z(C_0)-Z(E)+Z(H)\\
 S & (N+Z(C_0)+Z(E)+Z(H))_{--}\\
 U & 2I .
\end{array} \tag{4}
$$
The first two signed constraints follow from (1). Ordinary transpose preserves positivity. For $S$, every unit vector in the antisymmetric subspace has Schmidt rank at most two, since its coefficient matrix is a skew-symmetric matrix of odd size three. In a Schmidt basis write the vector as $a|00\rangle+b|11\rangle$ with $a,b\ge0$ and $a^2+b^2=1$. Transform $M$ by the corresponding conjugated local unitaries. Its diagonal entries are still at most one. Its positivity gives $|M_{01,10}|\le1$. The expectation of $M^\Gamma$ is at least $-2ab\ge-1$, proving $S\succeq0$. The inputs $AR,ART$ in SZY vanish here.

The remaining map, named $V$ in SZY, acts on $2I-C$ when their $R$ is set to zero. This $V$ is a map label, unrelated to the primal variable. We have $c>2$, so the input has a negative eigenvalue. On a rectangular region $x\in[l,u]$, $t\in[a,b]$ define
$$
 L=2u^2+b^2,\qquad d=\max(0,L-2).
$$
For the upper cube use $L=3$. In either case $c\le L$. Replace the input by
$$
 (2+d)I-C\succeq0. \tag{5}
$$
With $\Phi_V$ the corresponding completely positive map, this increases the sum of map outputs by $d\Phi_V(I)$. **We must subtract that matrix from the residual.** This accounts for the missing positivity assumption in the upper dual.

## 4. A row test on each entire region

For each map name $k$ the data specify a real Choi matrix $J_k$ in positive Gram blocks. In the given input-output index order
$$
 [\Phi_k(A)]_{ij}=\sum_{p,q} A_{pq}(J_k)_{9p+i,9q+j}.
$$
The blocks are integer matrices times their transposes divided by the square of the given denominator. Each Gram column reshapes to a matrix $K$ and gives $A\mapsto KAK^*$, proving positivity over complex inputs. The program checks that the block indices partition the required index set. All indices in the computation start at zero.

Define $F$ as $T^*PT$ minus the maps in (4) and minus $\Phi_V(2I-C)$ **before** the change (5). This is an algebraic identity, without using any sign for $2I-C$. Write
$$
 F=F_0(x,y,t)+\sum_{A\in\{H,E\}}\sum_{p,q=0}^8 A_{pq}F_{A,pq}.
$$
The fixed part is a polynomial of degree at most two. The coefficient matrices are obtained by substituting each ordered matrix unit, with ordinary transpose in the two transpose maps. We retain both off-diagonal units separately so complex Hermitian inputs are covered. Although single coefficients can be nonsymmetric, the evaluated residual is Hermitian.

For a polynomial $f$ let $|f|_{\rm coef}$ be the sum of the absolute values of its coefficients. For each row set
$$
 e_i=\frac{1}{n_i}\left(
 \sum_{j\ne i}|(F_0)_{ij}|_{\rm coef}
 +\sum_{A,p,q,j}|(F_{A,pq})_{ij}|\right),\qquad
 v_i=\frac{1}{n_i}\sum_j|[\Phi_V(I)]_{ij}|.
$$
If $\ell_i$ is a lower bound on $(F_0)_{ii}/n_i$ throughout the allowed part of a region, our test is
$$
 m_i=\ell_i-e_i-dv_i>0. \tag{6}
$$
Indeed $x,y,t\in[0,1]$ and $|A_{pq}|\le1$. Thus the diagonal entry of $F-d\Phi_V(I)$ minus the sum of absolute off-diagonal entries in that row is at least $n_i m_i$. Hermitian diagonal dominance implies positive definiteness. Adding the positive outputs from (4) and (5) gives $T^*PT\succ0$, hence $P\succ0$ since $T$ is invertible.

### Scalar bounds

For the first two collections use $\alpha=1/2$, the stored $\beta$ and $s=(1+\beta)/2$. The verifier checks $0\le\alpha\le s\le1$ and $sL\le2$ on every leaf. Put $l_y=\max(a,1-b^2)$. We have $y^2>1-t^2$ from $x\le1$ and $c>2$, so $y\ge l_y$. All eight entries
$$
 g=(x-l,u-x,y-l_y,u-y,t-a,b-t,x-y,y-t)
$$
are nonnegative. The scalar data supply a rational constant $\mu$, a sum of squares of affine polynomials, and nonnegative weights on $x^2+y^2+t^2-2$, $1$, the $g_j$ and the $g_jg_k$ for $j\le k$. Subtract that entire expression, including $\mu$, from $(F_0)_{ii}/n_i$ to get a polynomial remainder $f_i$. Then $\ell_i=\mu-|f_i|_{\rm coef}$ suffices. The program expands the polynomials coefficient by coefficient.

On the upper cube take $s=\alpha=2/3$. For the diagonal polynomial, keep its constant term, multiply each nonnegative quadratic coefficient by $(13/16)^2$ and keep every negative quadratic coefficient unchanged. The linear coefficients vanish. This gives $\ell_i$ without using any pre-rounded lower polynomials.

### Coverage and results

* For $1/640\le t\le1/10$ the six intervals are $[b/2,b]$ with $b=1/(10\cdot2^k)$ for $0\le k<6$. The associated range $1-b^2/2\le x\le1$ follows from $2x^2+t^2>2$.
* For $1/10\le t\le13/16$ one must have $x>13/16$ since $3(13/16)^2<2$. The verifier reconstructs the supplied binary subdivision of $[13/16,1]\times[1/10,13/16]$ in $(x,t)$. Each split covers both closed halves. Discarded boxes satisfy $2u^2+b^2<2$. All other leaves are matched bijectively to their certificates.
* For $t\ge13/16$ all three amplitudes belong to the upper cube $[13/16,1]^3$.

The [reproduction output](check_output.txt) gives the following minima for (6). The last column is rounded down to multiples of $10^{-6}$.

| Collection | Regions | Limiting certificate | Row | Lower bound |
|---|---:|---:|---:|---:|
| Dyadic | 6 | 5 | 8 | 0.000479 |
| Middle | 119 | 50 | 8 | 0.000031 |
| Upper | 1 | 0 | 3 | 0.019741 |

The smallest value is $318531043559987/10240000000000000000>3/100000$. In particular this is a positive residual of the proof, not an estimated gap between the two optimal values. All comparisons use exact rational arithmetic and the boxes cover continuous parameters. This finishes (2), hence the reverse inequality in §1 and the theorem.

## Attribution and scope

The SDP hierarchy and the question come from the sources listed in the [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15775). The shortening ansatz, Schmidt reduction, antisymmetric compression, small-parameter lemma, subdivisions and Gram data are due to [Wei Song, Xiao-Lan Zong and Ming Yang](https://arxiv.org/abs/2611.12993v3). The extension here is the upper-dual argument with the shifted input (5) and the exact row test (6) verifying that this change is affordable. No statement for larger local dimensions is assumed or proved.
