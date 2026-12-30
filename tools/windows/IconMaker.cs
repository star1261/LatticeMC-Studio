using System.Drawing;
using System.Drawing.Drawing2D;
using System.Drawing.Imaging;
using System.IO;
class Logo {
 static byte[] Render(int n) {
  using(Bitmap map=new Bitmap(512,512))using(Graphics g=Graphics.FromImage(map)){
    g.SmoothingMode=SmoothingMode.AntiAlias; g.ScaleTransform(8,8);
    var border=new GraphicsPath();
    border.AddArc(0,0,24,24,180,90);border.AddArc(40,0,24,24,270,90);
    border.AddArc(40,40,24,24,0,90);border.AddArc(0,40,24,24,90,90);border.CloseFigure();
    using(var fill=new LinearGradientBrush(new Point(0,0),new Point(64,64),Color.FromArgb(16,55,84),Color.FromArgb(9,30,47)))g.FillPath(fill,border);
    Point[] pts={new Point(32,10),new Point(52,21),new Point(52,43),new Point(32,54),new Point(12,43),new Point(12,21)};
    var pen=new Pen(Color.FromArgb(146,209,251),2.7f);g.DrawPolygon(pen,pts);
    var center=new Point(32,32);
    for(int i=0;i<6;i++){
        pen.Width=i%2==0?1.4f:2.7f;pen.DashStyle=i%2==0?DashStyle.Dot:DashStyle.Solid;
        g.DrawLine(pen,center,pts[i]);
    }
    foreach(Point q in pts)g.FillEllipse(Brushes.AliceBlue,q.X-4,q.Y-4,8,8);
    g.FillEllipse(new SolidBrush(Color.FromArgb(47,220,198)),25,25,14,14);
    using(Bitmap dest=new Bitmap(n,n))using(Graphics d=Graphics.FromImage(dest))using(MemoryStream ms=new MemoryStream()){
        d.InterpolationMode=InterpolationMode.HighQualityBicubic; d.DrawImage(map,0,0,n,n);
        dest.Save(ms,ImageFormat.Png); return ms.ToArray();
    }
  }
 }
 static void Main(){
    int[] sizes={16,24,32,48,64,128,256};
    byte[][] data=new byte[sizes.Length][];
    using(BinaryWriter w=new BinaryWriter(File.Create("LatticeMC.ico"))){
      w.Write((short)0);w.Write((short)1);w.Write((short)sizes.Length);
      int offset=6+16*sizes.Length;
      for(int i=0;i<sizes.Length;i++){
        int n=sizes[i]; data[i]=Render(n);
        w.Write((byte)n);w.Write((byte)n);w.Write((short)0);w.Write((short)1);w.Write((short)32);w.Write(data[i].Length);w.Write(offset);
        offset+=data[i].Length;
      }
      foreach(byte[] blob in data)w.Write(blob);
    }
 }
}