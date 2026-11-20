!  SSTEVX_DV: vector-direction forward mode for SSTEVX (one primal SSTEVX).
!
!  =====================================================================
SUBROUTINE SSTEVX_DV(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, abstol, &
&     m, w, wd, z, zd, ldz, work, workd, iwork, ifail, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range
  INTEGER, INTENT(IN) :: il, iu, ldz, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(5*n), ifail(n)
  REAL, INTENT(INOUT) :: d(*), e(*)
  REAL, INTENT(IN) :: dd(ndir, n), ed(ndir, n - 1)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  REAL :: work(5*n), workd(ndir, 5*n)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  INTEGER, PARAMETER :: wp = KIND(1.0e0)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  REAL, DIMENSION(:, :), ALLOCATABLE :: AB, Temp, Fmat, VtTdV, FVtTdV, zd_tmp

!     .. External Subroutines ..
  EXTERNAL :: SSTEVX, SGEMM, SGBMV, SHADAMARD

  CALL SSTEVX(JOBZ, RANGE, N, D, E, VL, VU, IL, IU, ABSTOL, M, W, Z, LDZ, &
&      WORK, IWORK, IFAIL, INFO)
  IF (INFO /= 0 .OR. M == 0) RETURN

  ALLOCATE(Fmat(M, M))
  Fmat = 0.0e0
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        IF (ABS(W(j) - W(i)) > 1.0_wp*EPSILON(1.0_wp)*MAX(ABS(W(i)), ABS(W(j)), 1.0_wp)) THEN
          Fmat(i, j) = 1.0e0/(W(j) - W(i))
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(AB(LDAB, N), Temp(N, M), VtTdV(M, M), FVtTdV(M, M), zd_tmp(N, M))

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

    DO j = 1, M
      CALL SGBMV('N', N, N, KL, KU, 1.0e0, AB, LDAB, Z(1, j), 1, 0.0e0, Temp(1, j), 1)
    END DO

    CALL SGEMM('T', 'N', M, M, N, 1.0e0, Z, LDZ, Temp, N, 0.0e0, VtTdV, M)

    DO i = 1, M
      wd(idir, i) = VtTdV(i, i)
    END DO

    CALL SHADAMARD('N', 'N', M, M, 1.0e0, Fmat, M, VtTdV, M, 0.0e0, FVtTdV, M)
    CALL SGEMM('N', 'N', N, M, M, 1.0e0, Z, LDZ, FVtTdV, M, 0.0e0, zd_tmp, N)
    DO j = 1, M
      DO i = 1, N
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(AB, Temp, Fmat, VtTdV, FVtTdV, zd_tmp)

END SUBROUTINE SSTEVX_DV
