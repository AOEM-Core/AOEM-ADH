 std::shared_ptr<const std::vector<V>> mesh;
 QByteArray last;
 Q_INVOKABLE QString reload(bool original){
  const auto dir=QCoreApplication::applicationDirPath();
  QFile file(dir+(original?"/baseline.asrm":"/live.asrm"));
  constexpr int bytes=Rig::N*12;
  static_assert(sizeof(V)==12);
  if(!file.open(QIODevice::ReadOnly)||file.size()!=bytes+96)return "WAIT";
  auto data=file.read(bytes+96);
  if(data.size()!=bytes+96)return "WAIT";
  if(data==last)return QString::fromLatin1(data.left(32)).trimmed();
  if(!panel||!panel->rig)return "WAIT";
  const auto& q=panel->rig->quads;
  auto hash=[](const QByteArray& b){return QCryptographicHash::hash(b,QCryptographicHash::Sha256);};
  if(hash(QByteArray(reinterpret_cast<const char*>(q.data()),q.size()*sizeof(q[0])))!=data.mid(32,32)
     ||hash(data.mid(96))!=data.mid(64,32))return "INVALID";
  auto next=std::make_shared<std::vector<V>>(Rig::N);
  std::memcpy(next->data(),data.constData()+96,bytes);
  for(auto p:*next)for(float f:{p.X,p.Y,p.Z})if(!std::isfinite(f)||std::abs(f)>2000)return "INVALID";
  mesh=next;last=data;update();
  auto label=QString::fromLatin1(data.left(32)).trimmed();
  qInfo()<<"Loaded"<<label<<panel->cameraState();
  return label;
 }
