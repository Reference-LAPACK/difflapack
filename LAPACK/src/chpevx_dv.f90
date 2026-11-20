!  CHPEVX_DV: vector-direction forward mode for CHPEVX (one primal CHPEVX).
!
!  =====================================================================
SUBROUTINE CHPEVX_DV(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, &
     abstol, m, w, wd, z, zd, ldz, work, workd, rwork, rworkd, iwork, ifail, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, ldz, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(5*n), ifail(n)
  COMPLEX, INTENT(INOUT) :: ap(*)
  COMPLEX, INTENT(IN) :: apd(n*(n + 1) / 2, ndir)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, n), zd(ndir, n, ldz)
  COMPLEX :: work(2*n), workd(ndir, 2*n)
  REAL :: rwork(7*n), rworkd(ndir, 7*n)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j, k

!     .. Local Arrays ..
  COMPLEX, DIMENSION(:), ALLOCATABLE :: aplocal
  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: ad_full, fmat
  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: vhad, vhadv, fvhadv, zd_tmp

!     .. Parameters ..
  COMPLEX, PARAMETER :: czero = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: cone = (1.0E0, 0.0E0)

!     .. External Subroutines ..
  LOGICAL :: LSAME
  EXTERNAL :: CHPEVX, CGEMM, CHADAMARD, LSAME

  k = n*(n + 1) / 2
  ALLOCATE(aplocal(k))
  aplocal(1:k) = ap(1:k)
  CALL CHPEVX(JOBZ, RANGE, UPLO, N, APLOCAL, VL, VU, IL, IU, &
       ABSTOL, M, W, Z, LDZ, WORK, RWORK, IWORK, IFAIL, INFO)
  IF (INFO /= 0) THEN
    DEALLOCATE(aplocal)
    RETURN
  END IF

  ap(1:k) = aplocal(1:k)

  ALLOCATE(fmat(m, m))
  fmat = czero
  DO i = 1, m
    DO j = 1, m
      IF (i /= j) THEN
        IF (ABS(w(j) - w(i)) > 1.0E0*EPSILON(1.0E0)*MAX(ABS(w(i)), ABS(w(j)), 1.0E0)) THEN
          fmat(i, j) = CMPLX(1.0E0/(w(j) - w(i)), 0.0E0)
        END IF
      END IF
    END DO
  END DO

  ALLOCATE(vhad(m, n), vhadv(m, m), fvhadv(m, m), ad_full(n, n), zd_tmp(n, m))

  DO idir = 1, ndir
    ad_full = czero
    k = 1
    IF (LSAME(uplo, 'U')) THEN
      DO j = 1, n
        DO i = 1, j
          ad_full(i, j) = apd(k, idir)
          ad_full(j, i) = CONJG(apd(k, idir))
          k = k + 1
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = j, n
          ad_full(i, j) = apd(k, idir)
          ad_full(j, i) = CONJG(apd(k, idir))
          k = k + 1
        END DO
      END DO
    END IF

    CALL CGEMM('C', 'N', m, n, n, cone, z, ldz, ad_full, n, czero, vhad, m)
    CALL CGEMM('N', 'N', m, m, n, cone, vhad, m, z, ldz, czero, vhadv, m)

    DO i = 1, m
      wd(idir, i) = REAL(vhadv(i, i))
    END DO

    CALL CHADAMARD('N', 'N', m, m, cone, fmat, m, vhadv, m, czero, fvhadv, m)
    CALL CGEMM('N', 'N', n, m, m, cone, z, ldz, fvhadv, m, czero, zd_tmp, n)
    DO j = 1, m
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(aplocal, fmat, vhad, vhadv, fvhadv, ad_full, zd_tmp)

END SUBROUTINE CHPEVX_DV
