! SSTEDC_B: reverse-mode adjoint for SSTEDC (symmetric tridiagonal, divide-and-conquer).
! Supports COMPZ = 'I' or 'V'. Uses provided (w, z) from primal output.
SUBROUTINE SSTEDC_B(compz, n, dd, ed, w, wd, z, zd, ldz, work, workd, iwork, info)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: compz
  INTEGER, INTENT(IN) :: n, ldz
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(INOUT) :: iwork(*)
  REAL, INTENT(OUT) :: dd(n)
  REAL, INTENT(OUT) :: ed(*)
  REAL, INTENT(IN) :: w(n), wd(n)
  REAL, INTENT(IN) :: z(ldz, *), zd(ldz, *)
  REAL, INTENT(INOUT) :: work(*), workd(*)

  LOGICAL :: LSAME
  EXTERNAL :: SSYMM_EIG_GILES_REVERSE_CORE, LSAME

  REAL, ALLOCATABLE :: ad(:, :), abar(:, :)
  INTEGER :: i, j, info_core

  info = 0
  IF (n < 1) RETURN
  IF (.NOT. (LSAME(compz, 'I') .OR. LSAME(compz, 'V'))) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(ad(n, n))
  CALL SSYMM_EIG_GILES_REVERSE_CORE(n, 'L', w, wd, z, zd, ldz, ad, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    DEALLOCATE(ad)
    RETURN
  END IF

  ALLOCATE(abar(n, n))
  abar = 0.0E0
  DO j = 1, n
    DO i = j, n
      IF (i == j) THEN
        abar(i, j) = ad(i, j)
      ELSE
        abar(i, j) = 0.5E0 * ad(i, j)
      END IF
      abar(j, i) = abar(i, j)
    END DO
  END DO

  DO i = 1, n
    dd(i) = abar(i, i)
  END DO
  IF (n > 1) THEN
    DO i = 1, n - 1
      ed(i) = 2.0E0 * abar(i + 1, i)
    END DO
  END IF

  DEALLOCATE(ad, abar)
END SUBROUTINE SSTEDC_B

