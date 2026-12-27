"""Enumerate connected Wick pairings for the two leading radial coefficients.

Python 3.10+, standard library. The group partition may join different
trace cycles. Empty cycles are represented separately as powers of r.
"""
from collections import Counter
from fractions import Fraction as F
from math import factorial,prod


def partitions(idx):
    if not idx:
        yield ()
        return
    for j in range(1,len(idx)):
        for p in partitions(idx[1:j]+idx[j+1:]):
            yield ((idx[0],idx[j]),)+p


def cycles(lengths,groups):
    # A Y_ij entry uses successive slots i,j of its trace.
    slots=[]
    start=0
    for d,h in zip(lengths,groups):
        slots.extend((i,start+(i+1-start)%d,h) for i in range(start,start+d))
        start+=d
    result=Counter()
    n=start
    g=max(groups)+1
    for p in partitions(tuple(range(n))):
        colors=list(range(n+g))
        def merge(i,j):
            a,b=colors[i],colors[j]
            if a!=b:
                for k in range(n+g):
                    if colors[k]==b:
                        colors[k]=a
        for i,j in p:
            x,y,a=slots[i]
            u,v,b=slots[j]
            merge(x,v)
            merge(y,u)
            merge(n+a,n+b)
        if len(set(colors[n:]))==1:
            result[len(set(colors[:n]))+sum(d==0 for d in lengths)]+=1
    return result


def check(lengths,deg,target):
    r=cycles(lengths,tuple(range(len(lengths))))
    den=prod(factorial(x) for x in lengths)*prod(factorial(m) for m in Counter(lengths).values())
    c=F((-1)**(sum(lengths)//2)*r[deg],den)
    print("single traces",lengths,"connected",dict(r),"leading",c)
    assert c==target
    assert max(r)==deg and min(r)>0 and all((deg-j)%2==0 for j in r)


def main():
    check([4],3,F(1,12))
    check([3,3],3,F(-1,6))
    check([6],4,F(-1,144))
    check([3,5],4,F(1,16))
    check([4,4],4,F(1,32))
    check([3,3,4],4,F(-1,4))
    check([3]*4,4,F(1,6))
    # Test the sine interactions, allowing empty cycles. The coefficient
    # after the ordered-pair sum is -(r^3-r)/(12*n^2*v).
    p=cycles([0,2],[0,0])
    q=cycles([1,1],[0,0])
    assert p==Counter({3:1}) and q==Counter({1:1})
    blocks=[([4],[0]),([3,3],[0,1])]
    for j in range(3):
        blocks.append(([j,2-j],[0,0]))
    for lengths,g in blocks:
        for j in range(3):
            r=cycles(lengths+[j,2-j],g+[max(g)+1]*2)
            assert set(r).issubset({2,4})
    for j in range(5):
        r=cycles([j,4-j],[0,0])
        assert set(r).issubset({2,4})
    print("The planar coefficients and all second-order double traces passed.")


if __name__=="__main__":
    main()

