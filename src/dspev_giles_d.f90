!  DSPEV_D: Forward-mode differentiated DSPEV (Symmetric Packed storage)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real symmetric matrix stored in packed format using the Giles formula.
!
!  Packed format: AP stores N*(N+1)/2 elements of the matrix
!  For UPLO='U': AP(i+(j-1)*j/2) = A(i,j) for 1<=i<=j
!  For UPLO='L': AP(i+(j-1)*(2*n-j)/2) = A(i,j) for j<=i<=n
!
!  =====================================================================
SUBROUTINE DSPEV_D(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: ldz, n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: ap(*)
  DOUBLE PRECISION, INTENT(IN) :: apd(*)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*), z(ldz, *), zd(ldz, *)
  DOUBLE PRECISION :: work(*), workd(*)

!     .. Local Scalars ..
  INTEGER :: i, j, k
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: AD_full, Fmat
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: VtAd, VtAdV, FVtAdV

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: DSPEV, DGEMM, DHADAMARD, LSAME

!     .. Executable Statements ..

  ! Unpack APD to full symmetric derivative matrix
  ALLOCATE(AD_full(N, N))
  AD_full = 0.0_wp
  k = 1
  IF (LSAME(UPLO, 'U')) THEN
    DO j = 1, N
      DO i = 1, j
        AD_full(i, j) = APD(k)
        AD_full(j, i) = APD(k)
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, N
        AD_full(i, j) = APD(k)
        AD_full(j, i) = APD(k)
        k = k + 1
      END DO
    END DO
  END IF

  ! Call DSPEV
  CALL DSPEV(JOBZ, UPLO, N, AP, W, Z, LDZ, WORK, INFO)
  
  IF (INFO /= 0) THEN
    DEALLOCATE(AD_full)
    RETURN
  END IF

  ! Build F matrix
  ALLOCATE(Fmat(N, N))
  Fmat = 0.0_wp
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        Fmat(i, j) = 1.0_wp / (W(j) - W(i))
      END IF
    END DO
  END DO

  ! Compute V^T * AD_full
  ALLOCATE(VtAd(N, N))
  CALL DGEMM('T', 'N', N, N, N, 1.0_wp, Z, LDZ, AD_full, N, 0.0_wp, VtAd, N)

  ! Compute (V^T * AD_full) * V
  ALLOCATE(VtAdV(N, N))
  CALL DGEMM('N', 'N', N, N, N, 1.0_wp, VtAd, N, Z, LDZ, 0.0_wp, VtAdV, N)

  ! Eigenvalue derivatives
  DO i = 1, N
    WD(i) = VtAdV(i, i)
  END DO

  ! Eigenvector derivatives
  ALLOCATE(FVtAdV(N, N))
  CALL DHADAMARD('N', 'N', N, N, 1.0_wp, Fmat, N, VtAdV, N, 0.0_wp, FVtAdV, N)
  CALL DGEMM('N', 'N', N, N, N, 1.0_wp, Z, LDZ, FVtAdV, N, 0.0_wp, ZD, LDZ)

  DEALLOCATE(AD_full, Fmat, VtAd, VtAdV, FVtAdV)

END SUBROUTINE DSPEV_D



