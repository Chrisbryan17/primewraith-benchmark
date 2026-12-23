import unittest, tempfile, subprocess, pathlib, math, random, struct, sys
ROOT=pathlib.Path(__file__).parent
def oracle(n):
    return [p for p in range(2,n+1) if all(p%d for d in range(2,math.isqrt(p)+1))]
class PrimeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory();cls.binary=str(pathlib.Path(cls.tmp.name)/'primewraith')
        subprocess.run(['g++','-std=c++17','-O2',str(ROOT/'primewraith.cpp'),'-o',cls.binary],check=True)
    @classmethod
    def tearDownClass(cls):cls.tmp.cleanup()
    def run_mode(self,mode,n,seg=17,groups=16):
        return subprocess.run([self.binary,mode,str(n),str(seg),str(groups)],capture_output=True,check=True,timeout=10)
    def test_small_boundaries(self):
        for n in [0,1,2,3,5,7,29,30,31,120,121,163,169]:
            with self.subTest(n=n):
                expected=oracle(n)
                for groups in [0,16]:
                    out=self.run_mode('count',n,17,groups).stdout.split()
                    self.assertEqual(tuple(map(int,out[:2])),(len(expected),sum(expected)))
    def test_random_and_segment_boundaries(self):
        rng=random.Random(42)
        for n in [509,510,511,999,1000]+[rng.randrange(170,3000) for _ in range(8)]:
            expected=oracle(n)
            for seg in [6,17,128]:
                out=self.run_mode('count',n,seg).stdout.split()
                self.assertEqual(tuple(map(int,out[:2])),(len(expected),sum(expected)))
    def test_ordered_text(self):
        for n in [100,1000,10000]:
            values=list(map(int,self.run_mode('emit',n).stdout.split()))
            self.assertEqual(values,oracle(n))
    def test_binary_output(self):
        data=self.run_mode('binary',1000).stdout
        self.assertEqual(len(data)%8,0)
        self.assertEqual(list(struct.unpack('='+str(len(data)//8)+'Q',data)),oracle(1000))
    def test_iterate(self):
        self.assertEqual(self.run_mode('iterate',1000).stdout.split()[:2],self.run_mode('count',1000).stdout.split()[:2])
    def test_bad_inputs_rejected(self):
        for args in [['count','-1'],['count','abc'],['count','100','0'],
                     ['count','100','17','1'],['count','509','1','16'],['count','100000001'],
                     ['count','18446744073709551616'],['bad','100'],
                     ['count','100','17','17']]:
            self.assertNotEqual(subprocess.run([self.binary]+args,capture_output=True).returncode,0)
if __name__=='__main__':unittest.main()
