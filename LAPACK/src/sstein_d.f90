!  SSTEIN_D: Forward-mode differentiated SSTEIN (eigenvectors only)
!
!  Computes eigenvectors of a symmetric tridiagonal matrix given eigenvalues.
!  SSTEIN requires eigenvalues as input (computed by SSTEBZ or SSTERF).
!
!  Tridiagonal storage: D(N) diagonal, E(N-1) off-diagonal
!
!  Derivative formula (Giles formula):
!    dV = V * (F ⊙ (V^T * dA * V))
!    where F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
!
!  =====================================================================
SUBROUTINE SSTEIN_D(n, d, dd, e, ed, m, w, wd, iblock, isplit, z, zd, ldz, &
                    work, workd, iwork, ifail, info)
  IMPLICIT NONE

  ! Arguments
  INTEGER, INTENT(IN) :: n, ldz, m
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(IN) :: iblock(*), isplit(*)
  INTEGER, INTENT(OUT) :: ifail(*)
  REAL, INTENT(IN) :: d(*), dd(*)  ! Diagonal and its derivative
  REAL, INTENT(IN) :: e(*), ed(*)  ! Off-diagonal and its derivative (N-1 elements)
  REAL, INTENT(IN) :: w(*)         ! Eigenvalues (input, M elements)
  REAL, INTENT(IN) :: wd(*)        ! Eigenvalue derivatives (input, M elements)
  REAL, INTENT(OUT) :: z(ldz, *), zd(ldz, *)  ! Eigenvectors and derivatives
  REAL :: work(*), workd(*)
  INTEGER :: iwork(*)

  ! Local: expand tridiagonal to full for derivative computation
  REAL, ALLOCATABLE :: a_full(:,:), ad_full(:,:)
  REAL, ALLOCATABLE :: Fmat(:,:)
  REAL, ALLOCATABLE :: VtAd(:,:), VtAdV(:,:), FVtAdV(:,:)

  ! Parameters
  REAL, PARAMETER :: DZERO = 0.0e0
  REAL, PARAMETER :: DONE = 1.0e0

  ! Local Scalars
  INTEGER :: i, j, k

  ! External
  EXTERNAL :: SSTEIN, SGEMM, SHADAMARD, SGBMV

  ! Call SSTEIN to compute eigenvectors from eigenvalues
  ! SSTEIN(N, D, E, M, W, IBLOCK, ISPLIT, Z, LDZ, WORK, IWORK, IFAIL, INFO)
  CALL SSTEIN(N, D, E, M, W, IBLOCK, ISPLIT, Z, LDZ, WORK, IWORK, IFAIL, INFO)

  IF (INFO /= 0) RETURN

  ! Expand tridiagonal derivative matrix to full format
  ! For tridiagonal: A(i,i) = D(i), A(i,i+1) = E(i), A(i+1,i) = E(i)
  ALLOCATE(a_full(N, N), ad_full(N, N))
  a_full = DZERO
  ad_full = DZERO
  
  ! Diagonal
  DO i = 1, N
    a_full(i, i) = D(i)
    ad_full(i, i) = DD(i)
  END DO
  
  ! Off-diagonal
  DO i = 1, N-1
    a_full(i, i+1) = E(i)
    ad_full(i, i+1) = ED(i)
    a_full(i+1, i) = E(i)
    ad_full(i+1, i) = ED(i)
  END DO

  ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
  ALLOCATE(Fmat(M, M))
  Fmat = DZERO
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        Fmat(i, j) = DONE / (W(j) - W(i))
      END IF
    END DO
  END DO

  ! Compute V^T * AD_full (only M columns of Z)
  ALLOCATE(VtAd(M, N))
  CALL SGEMM('T', 'N', M, N, N, DONE, Z, LDZ, ad_full, N, DZERO, VtAd, M)

  ! Compute (V^T * AD_full) * V
  ALLOCATE(VtAdV(M, M))
  CALL SGEMM('N', 'N', M, M, N, DONE, VtAd, M, Z, LDZ, DZERO, VtAdV, M)

  ! Eigenvector derivatives: dV = V * (F ⊙ (V^T * dA * V))
  ALLOCATE(FVtAdV(M, M))
  CALL SHADAMARD('N', 'N', M, M, DONE, Fmat, M, VtAdV, M, DZERO, FVtAdV, M)
  CALL SGEMM('N', 'N', N, M, M, DONE, Z, LDZ, FVtAdV, M, DZERO, ZD, LDZ)

  ! Add eigenvalue derivative contribution
  ! For SSTEIN, eigenvalues are input, so we need to handle their derivatives
  ! The eigenvector derivative formula assumes fixed eigenvalues
  ! But if eigenvalues have derivatives, we need to account for that
  ! For now, we compute eigenvector derivatives assuming dA only
  ! The eigenvalue derivatives wd are inputs but not used in the standard formula

  DEALLOCATE(a_full, ad_full, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE SSTEIN_D







