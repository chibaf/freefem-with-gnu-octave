# freefem-with-gnu-octave

<HTML>

<HEAD>
<TITLE>Working with Octave</TITLE>
<META http-equiv="Content-Type" content="text/html; charset=shift_jis">
<META NAME="keyword" lang="en" CONTENT="Working with Octave">
<META NAME="author" content="Fumihiro Chiba">
<META NAME="description" content="Freefem++: Working with Octave">
</HEAD>

<BODY><!-- BGCOLOR="#FFFFFF" background="http://homepage.mac.com/chibaf/back02.JPG">-->

<i><H1>Working with Octave</H1></i>
<h2>Problem: PDE</h2>
<p>We consider the following problem:</p>
<ul>
<p>(-Delta + 1)u=f in Omega, Delta=d^2/dx^2+d^2/dy^2</p>
<p>u=g on the boundary of Omega</p>
<img width="616" height="616" alt="image" src="https://github.com/user-attachments/assets/c092228d-cf0f-4763-a9e0-856a1822187c" />

<img width="616" height="616" alt="image" src="https://github.com/user-attachments/assets/8dcd7d66-35b8-45ea-87fb-dc117e5a5d67" />

</ul>

<h2>Generating mesh and matrices by Frefem++</h2>
<p>We choose the following f and g: f=-sin(x*y), g=0.</p>
<h3>Freefem code: generating matrices and nonhomogeneous data</h3>
<pre>
//   define borders

real rad=1.0;
int n1;
func f=-10*sin(x)*sin(y);
func g=0;
n1=64;
border a(t=0,2*pi){x=rad*(1-0.5*sin(2*t))*cos(t);y=rad*(1-0.25*cos(3*t))*sin(t);label=1;};

//   define domain and mesh
mesh Omega=buildmesh(a(n1));
savemesh(Omega,"./wwm.msh");
plot(Omega,ps="./Omega.eps");

//generate fem space
fespace Vh(Omega,P1);
Vh fh=f;

//define problem
varf mat1(u,v)=
  int2d(Omega)(dx(u)*dx(v)+dy(u)*dy(v)+u*v)+on(a,u=g);
varf mat2(u,v)= int2d(Omega)(u*v);

// define matrix and functions
matrix&lt;real&gt; a1=mat1(Vh,Vh);
matrix&lt;real&gt; b1=mat2(Vh,Vh);

//  write the sparse matrix A
 {
  ofstream file("./mat1.dat");
  file &lt;&lt; a1 &lt;&lt; endl;
 }

//  write the sparse matrix B
 {
  ofstream file("./mat2.dat");
  file &lt;&lt; b1 &lt;&lt; endl;
 }

//  write the nonhomogenous trem f
{ 
ofstream file("./f.dat"); 
file &lt;&lt; fh[]; 
} 
</pre>

<h2>Solving equation by Octave</a>
<h3>Octave code: reading and generating a sparse matrix</h3>
<pre>
function sm=mksm(fid)

fgetl(fid);
fgetl(fid);
fgetl(fid);

[n1,n2,n3,n4]=fscanf(fid,"%d %d %d %d","C");
nn=[n1,n2];
ix1=zeros(n4,1);
ix2=zeros(n4,1);
a=zeros(n4,1);

for i=1:n4
 [ix1(i,1),ix2(i,1),a(i,1)]=fscanf(fid,"%d %d %lf","C");
 endfor

 sm=sparse(ix1,ix2,a,n1,n1);

end
</pre>

<h3>Octave code: reading a nonhomogeneous term</h3>
<pre>
function f=rf(fid)
n1=fscanf(fid,"%d","C");
f=zeros(n1,1);
for i=1:n1
 f(i,1)=fscanf(fid,"%lf","C");
end
end
</pre>

<h3>Octave code: saving a solution</h3>
<pre>
function sf(fid,f)
n1=length(f);
fprintf(fid,"%d \n",n1);
for i=1:n1
 fprintf(fid,"%e \n",f(i));
end
end</pre>

<h3>gnuplot operation: solving the problem</h3>
<pre>
octave-3.0.1:5&gt; fid=fopen("mat1.dat","r")
fid =  4
octave-3.0.1:6&gt; sa=mksm(fid);
octave-3.0.1:7&gt; fclose(fid)
ans = 0
octave-3.0.1:8&gt; fid=fopen("mat2.dat","r")
fid =  4
octave-3.0.1:9&gt; sm=mksm(fid);
octave-3.0.1:10&gt; fclose(fid)
ans = 0
octave-3.0.1:11&gt; fid=fopen("f.dat","r")
fid =  4
octave-3.0.1:12&gt; f=rf(fid);
octave-3.0.1:13&gt; fclose(fid)
ans = 0
octave-3.0.1:14&gt; s=sa\(sm*f);
octave-3.0.1:15&gt; fid=fopen("s.d","w")
fid =  4
octave-3.0.1:16&gt; sf(fid,s)
octave-3.0.1:17&gt; fclose(fid)
ans = 0
</pre>

<h2>Freefem++ code: displaying solution and generating medit data and gnuplot data</h2>
<pre>
string dr,fn;
dr="./";

mesh Omega = readmesh(dr+"wwo.msh");
//plot(Omega,ps=dr+"s.eps");
fespace femp1(Omega,P1);
femp1 s;

fn=dr+"s.d";
{
ifstream file(fn);
file &gt;&gt; s[] ;
}

//displaying the solution
plot(s,fill=1,ps=dr+"ss.eps",wait=1);

//generate medit data
savemesh(Omega,"./s",[x,y,s]);

//generate gnuplot data
{ofstream ff("s.txt"); 
for(int i=0;i&lt;Omega.nt;i++)
 {for (int j=0; j&lt;3; j++)
ff&lt;&lt;Omega[i][j].x &lt;&lt; " " &lt;&lt; Omega[i][j].y &lt;&lt; " " &lt;&lt; s[][femp1(i,j)] &lt;&lt; endl; 
ff&lt;&lt;Omega[i][0].x &lt;&lt; " " &lt;&lt; Omega[i][0].y &lt;&lt;" " &lt;&lt; s[][femp1(i,0)] &lt;&lt;" \n\n\n";
 } 
} 
</pre>
<img width="616" height="616" alt="image" src="https://github.com/user-attachments/assets/6367d3c8-b071-46c6-968b-18b2cce689a3" />

<img width="600" height="600" alt="image" src="https://github.com/user-attachments/assets/d80e3efa-e5b7-48f3-a158-f8b57b5cdb5a" />


<h2>gnuplot operation: displaying the solution</h2>
<pre>
gnuplot&gt; set palette rgbformulae 30,31,32
gnuplot&gt; splot "s.txt" w l pal
gnuplot&gt; set term png
Terminal type set to 'png'
Options are 'nocrop medium '
gnuplot&gt; set output "u.png"
gnuplot&gt; replot
smooth palette in png: available 157 color positions; using 157 of them
</pre>
<p><img src="./u.png" align=Top alt="The solution by octave: gnuplot" width="640" height="480"><br>The solution by octave: gnuplot</p>


<br>
 <A HREF="../"><p><b>Back</b></p></a>
<br>
<p>Last update on 17/May/2008</p>

</BODY>

</HTML>
