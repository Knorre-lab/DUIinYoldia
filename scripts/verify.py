"""Numerical and file-level regression checks. Run after building all panels."""
from xml.etree import ElementTree
from PIL import Image
from common import OUT, DATA, ROOT, pd, np, fasta

def verify():
    for name in [str(i) for i in range(1,9)]+[f'S{i}' for i in range(1,13)]:
        with Image.open(OUT/f'Fig{name}.png') as fig:
            assert min(fig.size)>500
            fig.verify()
        if name!='8':
            ElementTree.parse(OUT/f'Fig{name}.svg')
    for actual,control in [('pairwise','distances'),('Figure5_summary','Figure5_summary'),('S12_order','S12_order')]:
        ref=pd.read_csv(ROOT/'checks'/(control+'.csv'))
        df=pd.read_csv(OUT/(actual+'.csv'))
        pd.testing.assert_frame_equal(df[ref.columns],ref,rtol=1e-10,atol=1e-12)
    fits=pd.read_csv(OUT/'S4_fits.csv')
    np.testing.assert_allclose(fits.iloc[:,1:].round(2),[[-1.33,.96,.98],[-1.19,.53,.74]])
    nt=fasta(DATA/'orfan/orfan_all7_M_orf_nt.fasta')
    aa=fasta(DATA/'orfan/orfan_all7_M_orf_proteins.fasta')
    assert len(nt)==len(aa)==8 and all(len(x)==360 for x in nt.values())
    qc=pd.read_csv(DATA/'orfan/orfan_all7_QC.csv')
    for row in qc.itertuples():
        assert sum(x in 'ACGT' for x in nt[row.sample])==row.nucleotides_callable
    print('Verified 20 figures, 715 distances, six Figure 5 contrasts, S4 fits, ORFan calls and S12 order.')
