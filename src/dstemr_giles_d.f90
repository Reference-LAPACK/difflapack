!  DSTEMR_D: Forward-mode differentiated DSTEMR (MRRR algorithm)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real symmetric tridiagonal matrix using the Multiple Relatively Robust
!  Representations (MRRR) algorithm.
!
!  Tridiagonal storage: D(N) diagonal, E(N) off-diagonal
!  NOTE: DSTEMR uses E(N) as workspace, so E must be dimensioned as E(N), not E(N-1)
!
!  Derivative formula (Giles formula):
!    dλ_i = (V^T * dA * V)_{ii}
!    dV = V * (F ⊙ (V^T * dA * V))
!    where F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
!
!  =====================================================================
!  OPTIMIZATION: Uses DGBMV for banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE DSTEMR_D(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, m, w, wd, z, zd, ldz, &
                    nzc, isuppz, tryrac, work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE

  ! Arguments
  CHARACTER, INTENT(IN) :: jobz, range
  INTEGER, INTENT(IN) :: n, il, iu, ldz, nzc, lwork, liwork
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: vl, vu
  LOGICAL, INTENT(IN) :: tryrac
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*)  ! E must be dimensioned as E(N) for DSTEMR
  DOUBLE PRECISION, INTENT(IN) :: dd(*), ed(*)  ! ED must also be E(N)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  INTEGER, INTENT(OUT) :: isuppz(*)
  DOUBLE PRECISION :: work(*), workd(*)
  INTEGER :: iwork(*)

  ! Parameters
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

  ! Local Scalars
  INTEGER :: i, j
  LOGICAL :: compute_z
  LOGICAL, EXTERNAL :: LSAME

  ! Local Arrays
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: AB, Temp, Fmat, VtTdV, FVtTdV

  ! External
  EXTERNAL :: DSTEMR, DGEMM, DGBMV, DHADAMARD

  compute_z = LSAME(jobz, 'V')

  ! Call DSTEMR to compute eigenvalues and eigenvectors
  ! DSTEMR(JOBZ, RANGE, N, D, E, VL, VU, IL, IU, M, W, Z, LDZ, NZC, ISUPPZ, TRYRAC, WORK, LWORK, IWORK, LIWORK, INFO)
  CALL DSTEMR(JOBZ, RANGE, N, D, E, VL, VU, IL, IU, M, W, Z, LDZ, NZC, ISUPPZ, TRYRAC, WORK, LWORK, IWORK, LIWORK, INFO)

  IF (INFO /= 0 .OR. M == 0) RETURN

  ! Store dA in banded format
  ! AB(1,j) = superdiagonal: E(j-1) for j>=2
  ! AB(2,j) = diagonal: D(j)
  ! AB(3,j) = subdiagonal: E(j) for j<N
  ALLOCATE(AB(LDAB, N))
  AB = ZERO
  DO j = 1, N
    AB(2, j) = DD(j)
  END DO
  DO j = 2, N
    AB(1, j) = ED(j-1)  ! E(j-1) for j>=2
  END DO
  DO j = 1, N-1
    AB(3, j) = ED(j)    ! E(j) for j<N
  END DO

  ! Initialize derivatives
  DO i = 1, M
    WD(i) = ZERO
    IF (compute_z) THEN
      DO j = 1, N
        ZD(j, i) = ZERO
      END DO
    END IF
  END DO

  IF (compute_z) THEN
    ! Compute Temp = dA * V using DGBMV (banded matrix-vector multiply)
    ! Only compute for M columns (selected eigenvalues)
    ALLOCATE(Temp(N, M))
    DO j = 1, M
      CALL DGBMV('N', N, N, KL, KU, ONE, AB, LDAB, Z(1,j), 1, ZERO, Temp(1,j), 1)
    END DO

    ! Compute VtTdV = V^T * Temp (= V^T * dA * V)
    ALLOCATE(VtTdV(M, M))
    CALL DGEMM('T', 'N', M, M, N, ONE, Z, LDZ, Temp, N, ZERO, VtTdV, M)

    ! Eigenvalue derivatives: dλ_i = (V^T * dA * V)_{ii}
    DO i = 1, M
      WD(i) = VtTdV(i, i)
    END DO

    ! Build F matrix: F(i,j) = 1/(λ_j - λ_i) for i≠j, 0 for i=j
    ALLOCATE(Fmat(M, M))
    Fmat = ZERO
    DO i = 1, M
      DO j = 1, M
        IF (i /= j) THEN
          Fmat(i, j) = ONE / (W(j) - W(i))
        END IF
      END DO
    END DO

    ! Eigenvector derivatives: dV = V * (F ⊙ (V^T * dA * V))
    ALLOCATE(FVtTdV(M, M))
    CALL DHADAMARD('N', 'N', M, M, ONE, Fmat, M, VtTdV, M, ZERO, FVtTdV, M)
    CALL DGEMM('N', 'N', N, M, M, ONE, Z, LDZ, FVtTdV, M, ZERO, ZD, LDZ)

    DEALLOCATE(Temp, Fmat, VtTdV, FVtTdV)
  ELSE
    ! Eigenvalues only - need eigenvectors for derivative computation
    ! For now, set derivatives to zero
    ! In practice, one could call DSTEMR with JOBZ='V' internally
    DO i = 1, M
      WD(i) = ZERO
    END DO
  END IF

  DEALLOCATE(AB)

END SUBROUTINE DSTEMR_D







