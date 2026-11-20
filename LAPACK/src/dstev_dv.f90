!  DSTEV_DV: vector-direction forward mode for DSTEV (one primal DSTEV).
!
!  =====================================================================
SUBROUTINE DSTEV_DV(jobz, n, d, dd, e, ed, z, zd, ldz, work, workd, lwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: ldz, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: d(n), e(max(1, n - 1))
  DOUBLE PRECISION, INTENT(INOUT) :: dd(ndir, n), ed(ndir, max(1, n - 1))
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0
  INTEGER, PARAMETER :: wp = KIND(1.0d0)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: AB, Temp, Fmat, VtTdV, FVtTdV, zd_tmp

!     .. External Subroutines ..
  EXTERNAL :: DSTEV, DGEMM, DGBMV, DHADAMARD

  IF (lwork == -1) THEN
    IF (n <= 1) THEN
      work(1) = 1.0d0
    ELSE
      work(1) = DBLE(max(1, 2*n - 2))
    END IF
    info = 0
    RETURN
  END IF

  CALL DSTEV(JOBZ, N, D, E, Z, LDZ, WORK, INFO)
  IF (INFO /= 0) RETURN

  ALLOCATE(Fmat(N, N))
  Fmat = ZERO
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        IF (ABS(D(j) - D(i)) > 1.0_wp*EPSILON(1.0_wp)*MAX(ABS(D(i)), ABS(D(j)), 1.0_wp)) THEN
          Fmat(i, j) = ONE/(D(j) - D(i))
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(AB(LDAB, N), Temp(N, N), VtTdV(N, N), FVtTdV(N, N), zd_tmp(N, N))

  DO idir = 1, ndir
    AB = ZERO
    DO j = 1, N
      AB(2, j) = dd(idir, j)
    END DO
    DO j = 2, N
      AB(1, j) = ed(idir, j - 1)
    END DO
    DO j = 1, N - 1
      AB(3, j) = ed(idir, j)
    END DO

    DO j = 1, N
      CALL DGBMV('N', N, N, KL, KU, ONE, AB, LDAB, Z(1, j), 1, ZERO, Temp(1, j), 1)
    END DO

    CALL DGEMM('T', 'N', N, N, N, ONE, Z, LDZ, Temp, N, ZERO, VtTdV, N)

    DO i = 1, N
      dd(idir, i) = VtTdV(i, i)
    END DO

    CALL DHADAMARD('N', 'N', N, N, ONE, Fmat, N, VtTdV, N, ZERO, FVtTdV, N)
    CALL DGEMM('N', 'N', N, N, N, ONE, Z, LDZ, FVtTdV, N, ZERO, zd_tmp, N)
    DO j = 1, N
      DO i = 1, N
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(AB, Temp, Fmat, VtTdV, FVtTdV, zd_tmp)

END SUBROUTINE DSTEV_DV
