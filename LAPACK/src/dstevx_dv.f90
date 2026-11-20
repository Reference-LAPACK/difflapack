!  DSTEVX_DV: vector-direction forward mode for DSTEVX (one primal DSTEVX).
!
!  =====================================================================
SUBROUTINE DSTEVX_DV(jobz, range, n, d, dd, e, ed, vl, vu, il, iu, abstol, &
&     m, w, wd, z, zd, ldz, work, workd, iwork, ifail, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range
  INTEGER, INTENT(IN) :: il, iu, ldz, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(5*n), ifail(n)
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*)
  DOUBLE PRECISION, INTENT(IN) :: dd(ndir, n), ed(ndir, n - 1)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(5*n), workd(ndir, 5*n)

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
  EXTERNAL :: DSTEVX, DGEMM, DGBMV, DHADAMARD

  CALL DSTEVX(JOBZ, RANGE, N, D, E, VL, VU, IL, IU, ABSTOL, M, W, Z, LDZ, &
&      WORK, IWORK, IFAIL, INFO)
  IF (INFO /= 0 .OR. M == 0) RETURN

  ALLOCATE(Fmat(M, M))
  Fmat = ZERO
  DO i = 1, M
    DO j = 1, M
      IF (i /= j) THEN
        IF (ABS(W(j) - W(i)) > 1.0_wp*EPSILON(1.0_wp)*MAX(ABS(W(i)), ABS(W(j)), 1.0_wp)) THEN
          Fmat(i, j) = ONE/(W(j) - W(i))
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(AB(LDAB, N), Temp(N, M), VtTdV(M, M), FVtTdV(M, M), zd_tmp(N, M))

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

    DO j = 1, M
      CALL DGBMV('N', N, N, KL, KU, ONE, AB, LDAB, Z(1, j), 1, ZERO, Temp(1, j), 1)
    END DO

    CALL DGEMM('T', 'N', M, M, N, ONE, Z, LDZ, Temp, N, ZERO, VtTdV, M)

    DO i = 1, M
      wd(idir, i) = VtTdV(i, i)
    END DO

    CALL DHADAMARD('N', 'N', M, M, ONE, Fmat, M, VtTdV, M, ZERO, FVtTdV, M)
    CALL DGEMM('N', 'N', N, M, M, ONE, Z, LDZ, FVtTdV, M, ZERO, zd_tmp, N)
    DO j = 1, M
      DO i = 1, N
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(AB, Temp, Fmat, VtTdV, FVtTdV, zd_tmp)

END SUBROUTINE DSTEVX_DV
