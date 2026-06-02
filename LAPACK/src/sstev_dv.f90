!  SSTEV_DV: vector-direction forward mode for SSTEV (one primal SSTEV).
!
!  =====================================================================
SUBROUTINE SSTEV_DV(jobz, n, d, dd, e, ed, z, zd, ldz, work, workd, lwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz
  INTEGER, INTENT(IN) :: ldz, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  REAL, INTENT(INOUT) :: d(n), e(max(1, n - 1))
  REAL, INTENT(INOUT) :: dd(ndir, n), ed(ndir, max(1, n - 1))
  REAL, INTENT(OUT) :: z(ldz, n), zd(ndir, ldz, n)
  REAL :: work(*), workd(MAX(1, LWORK), ndir)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  INTEGER, PARAMETER :: wp = KIND(1.0e0)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  REAL, DIMENSION(:, :), ALLOCATABLE :: AB, Temp, Fmat, VtTdV, FVtTdV, zd_tmp

!     .. External Subroutines ..
  EXTERNAL :: SSTEV, SGEMM, SGBMV, SHADAMARD

  IF (lwork == -1) THEN
    IF (n <= 1) THEN
      work(1) = 1.0e0
    ELSE
      work(1) = REAL(max(1, 2*n - 2))
    END IF
    info = 0
    RETURN
  END IF

  CALL SSTEV(JOBZ, N, D, E, Z, LDZ, WORK, INFO)
  IF (INFO /= 0) RETURN

  ALLOCATE(Fmat(N, N))
  Fmat = 0.0e0
  DO i = 1, N
    DO j = 1, N
      IF (i /= j) THEN
        IF (ABS(D(j) - D(i)) > 1.0_wp*EPSILON(1.0_wp)*MAX(ABS(D(i)), ABS(D(j)), 1.0_wp)) THEN
          Fmat(i, j) = 1.0e0/(D(j) - D(i))
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(AB(LDAB, N), Temp(N, N), VtTdV(N, N), FVtTdV(N, N))
  ALLOCATE(zd_tmp(ldz, n))

  DO idir = 1, ndir
    AB = 0.0e0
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
      CALL SGBMV('N', N, N, KL, KU, 1.0e0, AB, LDAB, Z(1, j), 1, 0.0e0, Temp(1, j), 1)
    END DO

    CALL SGEMM('T', 'N', N, N, N, 1.0e0, Z, LDZ, Temp, N, 0.0e0, VtTdV, N)

    DO i = 1, N
      dd(idir, i) = VtTdV(i, i)
    END DO

    CALL SHADAMARD('N', 'N', N, N, 1.0e0, Fmat, N, VtTdV, N, 0.0e0, FVtTdV, N)
    CALL SGEMM('N', 'N', N, N, N, 1.0e0, Z, LDZ, FVtTdV, N, 0.0e0, zd_tmp, LDZ)
    DO j = 1, n
      DO i = 1, ldz
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(AB, Temp, Fmat, VtTdV, FVtTdV, zd_tmp)

END SUBROUTINE SSTEV_DV
