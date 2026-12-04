!  CGEESX_D: Forward-mode differentiated CGEESX (expert single precision complex Schur)
!
!  Eigenvalue derivatives for A = VS*T*VS^H:
!    dλ_i = y_i^H * dA * x_i / (y_i^H * x_i)
!  where x_i, y_i are right/left eigenvectors of A.
!
!  =====================================================================
SUBROUTINE CGEESX_D(jobvs, sort, select, sense, n, a, ad, lda, sdim, &
                    w, wd, vs, vsd, ldvs, rconde, rcondv, &
                    work, workd, lwork, rwork, rworkd, bwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvs, sort, sense
  INTEGER, INTENT(IN) :: lda, ldvs, lwork, n
  INTEGER, INTENT(OUT) :: sdim, info
  REAL, INTENT(OUT) :: rconde, rcondv
  COMPLEX, INTENT(INOUT) :: a(lda, *)
  COMPLEX, INTENT(IN) :: ad(lda, *)
  COMPLEX, INTENT(OUT) :: w(*), wd(*)
  COMPLEX, INTENT(OUT) :: vs(ldvs, *), vsd(ldvs, *)
  COMPLEX :: work(*), workd(*)
  REAL :: rwork(*), rworkd(*)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: EIG_TOL = 1.0E-5

  INTEGER :: i, j, kk, lwmin, m_out, info2
  REAL :: diff_mag
  COMPLEX, ALLOCATABLE :: T_schur(:,:), VR(:,:), VL(:,:)
  COMPLEX, ALLOCATABLE :: XR(:,:), YL(:,:), dA_x(:), ytmp(:)
  COMPLEX, ALLOCATABLE :: Gmat(:,:), Pmat(:,:), temp(:,:)
  COMPLEX :: yhdax, yhx, cval
  REAL :: rwork_trevc(2*N)
  COMPLEX :: work_trevc(2*N)

  LOGICAL :: LSAME, compute_vs, sel_all(N)
  EXTERNAL :: CGEESX, LSAME, CGEMM, CTREVC

  compute_vs = LSAME(jobvs, 'V')

  IF (N <= 0) THEN
    lwmin = 1
  ELSE
    lwmin = 2 * N
  END IF
  IF (LWORK /= -1 .AND. LWORK < lwmin) THEN
    INFO = -19
    RETURN
  END IF

  CALL CGEESX(jobvs, sort, select, sense, N, A, LDA, SDIM, W, VS, LDVS, &
              RCONDE, RCONDV, WORK, LWORK, RWORK, BWORK, INFO)

  IF (INFO /= 0) RETURN

  DO i = 1, N
    WD(i) = CZERO
    DO j = 1, N
      vsd(j, i) = CZERO
    END DO
  END DO

  DO i = 1, N
    DO j = i+1, N
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -200
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(T_schur(N, N), VR(N, N), VL(N, N))
  ALLOCATE(XR(N, N), YL(N, N), dA_x(N), ytmp(N))

  DO j = 1, N
    DO i = 1, N
      T_schur(i, j) = A(i, j)
    END DO
  END DO

  sel_all = .TRUE.
  CALL CTREVC('B', 'A', sel_all, N, T_schur, N, VL, N, VR, N, N, m_out, &
              work_trevc, rwork_trevc, info2)

  CALL CGEMM('N', 'N', N, N, N, CONE, VS, LDVS, VR, N, CZERO, XR, N)
  CALL CGEMM('N', 'N', N, N, N, CONE, VS, LDVS, VL, N, CZERO, YL, N)

  DO i = 1, N
    CALL CGEMV_MANUAL(N, AD, LDA, XR(1,i), dA_x)
    yhdax = CZERO
    yhx = CZERO
    DO j = 1, N
      yhdax = yhdax + CONJG(YL(j, i)) * dA_x(j)
      yhx = yhx + CONJG(YL(j, i)) * XR(j, i)
    END DO
    WD(i) = yhdax / yhx
  END DO

  DEALLOCATE(T_schur, VR, VL, XR, YL, dA_x, ytmp)

  IF (compute_vs .AND. N > 1) THEN
    ALLOCATE(Gmat(N, N), Pmat(N, N), temp(N, N))

    CALL CGEMM('N', 'N', N, N, N, CONE, AD, LDA, VS, LDVS, CZERO, temp, N)
    CALL CGEMM('C', 'N', N, N, N, CONE, VS, LDVS, temp, N, CZERO, Gmat, N)

    Pmat = CZERO

    DO i = N, 2, -1
      DO j = 1, i - 1
        cval = CONJG(Gmat(i, j))

        DO kk = 1, j - 1
          cval = cval + Pmat(kk, i) * CONJG(A(kk, j))
        END DO

        DO kk = i + 1, N
          cval = cval - CONJG(A(i, kk)) * Pmat(j, kk)
        END DO

        Pmat(j, i) = cval / CONJG(A(i, i) - A(j, j))
      END DO
    END DO

    DO j = 1, N
      DO i = j + 1, N
        Pmat(i, j) = -CONJG(Pmat(j, i))
      END DO
    END DO

    CALL CGEMM('N', 'N', N, N, N, CONE, VS, LDVS, Pmat, N, CZERO, temp, N)
    DO j = 1, N
      DO i = 1, N
        vsd(i, j) = temp(i, j)
      END DO
    END DO
    DEALLOCATE(Gmat, Pmat, temp)
  END IF

CONTAINS

  SUBROUTINE CGEMV_MANUAL(nn, AA, ldaa, xx, yy)
    INTEGER, INTENT(IN) :: nn, ldaa
    COMPLEX, INTENT(IN) :: AA(ldaa, *), xx(*)
    COMPLEX, INTENT(OUT) :: yy(*)
    INTEGER :: ii, jj
    DO ii = 1, nn
      yy(ii) = CZERO
      DO jj = 1, nn
        yy(ii) = yy(ii) + AA(ii, jj) * xx(jj)
      END DO
    END DO
  END SUBROUTINE

END SUBROUTINE CGEESX_D
